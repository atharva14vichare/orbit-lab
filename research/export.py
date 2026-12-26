"""Pack the study results into one small file for the 3D page.

    python -m research.export
"""
import json

import numpy as np
from scipy.interpolate import CubicHermiteSpline

from . import data
from .dynamics import Frame
from .mission import MU_MARS, R_MARS, RESULTS, NearMars, coast

AU = 149597870.7
TARGET = RESULTS.parent / "orbitlab" / "web" / "data" / "research.json"
TILT = np.radians(23.43929111)
ECLIPTIC = np.array([[1, 0, 0], [0, np.cos(TILT), np.sin(TILT)], [0, -np.sin(TILT), np.cos(TILT)]])


def rows(t, r, v, start, digits=3):
    return [[round(float(a - start), 1), *np.round(p, digits).tolist(), *np.round(w, 7).tolist()] for a, p, w in zip(t, r, v)]


def ellipse(r, v, mu, n=240):
    """Points of the closed two-body orbit through a state."""
    h, R = np.cross(r, v), np.linalg.norm(r)
    e = np.cross(v, h) / mu - r / R
    ecc = np.linalg.norm(e)
    x, z = e / ecc, h / np.linalg.norm(h)
    f = np.linspace(0, 2 * np.pi, n + 1)
    return ((h @ h / mu) / (1 + ecc * np.cos(f)))[:, None] * (np.cos(f)[:, None] * x + np.sin(f)[:, None] * np.cross(z, x))


def angle(t, year):
    """How far the Earth has turned at a TT time."""
    E = Frame(year)(t)
    return float(np.arctan2(E[0, 1], E[0, 0]))


def arrival(burn):
    """The path around Mars, and the path the craft would have taken with its engine off."""
    t, r, v = data.horizons("mom_orbit")
    tb, rb, vb = data.horizons("burn_8")
    out = (t < tb[0]) | (t > tb[-1])
    t, r, v = (np.concatenate(x) for x in ((t[out], tb), (r[out], rb), (v[out], vb)))
    order = np.argsort(t)
    path = CubicHermiteSpline(t[order], r[order], v[order])
    fine = np.arange(t.min(), t.max(), 60)
    size = np.linalg.norm(path(fine), axis=1)
    fine = fine[(size < 15000) | (np.arange(len(fine)) % 20 == 0)]

    ignition = data.tt(data.dt.datetime.fromisoformat(burn["start"]))
    k = np.searchsorted(tb, ignition, side="right") - 1
    later = tb[k] + np.arange(60, 86400 * 1.5, 60)
    free = np.asarray(coast(NearMars(), tb[k], rb[k], vb[k], later))[:, :3]
    miss = np.linalg.norm(free, axis=1)
    free = free[(miss < 15000) | (np.arange(len(free)) % 20 == 0)]

    low = np.linalg.norm(path(np.arange(ignition + 86400, t.max(), 10)), axis=1)
    dips = np.flatnonzero((low[1:-1] < low[:-2]) & (low[1:-1] < low[2:])) + 1
    sun = -data.curve("mars_sun")(ignition)
    return dict(start=str(data.utc(t.min()))[:19], path=rows(fine, path(fine), path(fine, 1), t.min(), 2), free=np.round(free, 1).tolist(),
                miss=float(miss.min() - R_MARS), period=float(np.diff(dips).mean() * 10), low=burn["after"]["perigee"], high=burn["after"]["apogee"],
                radius=R_MARS, mu=MU_MARS, pole=NearMars.pole.tolist(), sun=(sun / np.linalg.norm(sun)).tolist(),
                angle=float(np.radians((176.630 + 350.89198226 * t.min() / 86400) % 360)))      # IAU prime meridian of Mars


def main():
    mission, forces, tracking = (json.loads((RESULTS / f"{n}.json").read_text()) for n in ("mission", "forces", "tracking"))
    t, r, v = data.horizons("mom_earth")
    size = np.linalg.norm(r, axis=1)
    keep = (size < 40000) | (np.arange(len(t)) % 3 == 0)
    keep &= t < data.tt(data.dt.datetime(2013, 12, 2, 12))
    near = dict(path=rows(t[keep], r[keep], v[keep], t[0]), start=str(data.utc(t[0]))[:19], angle=angle(t[0], 2013))
    ts, rs, vs = data.horizons("mom_sun")
    flat = lambda x: x @ ECLIPTIC.T
    pick = slice(None, None, 4)
    cruise = dict(start=str(data.utc(ts[0]))[:19], path=rows(ts[pick], flat(rs[pick]) / AU, flat(vs[pick]) / AU, ts[0], 6))
    for row, w in zip(cruise["path"], flat(vs[pick]) / AU):
        row[4:] = [float(f"{x:.6g}") for x in w]
    for name in ("earth", "mars"):
        day = np.arange(ts[0], ts[-1] + 1, 86400 * 2)
        cruise[name] = np.round(flat(data.curve(name + "_sun")(day)) / AU, 5).tolist()
        _, rp, vp = data.horizons(name + "_sun")
        k = len(rp) // 2
        cruise[name + "_ring"] = np.round(ellipse(flat(rp[k]), flat(vp[k]), 132712440041.94) / AU, 5).tolist()
    mars = arrival(next(b for b in mission["burns"] if b["body"] == "Mars"))
    for b in mission["burns"]:
        b.pop("middle", None)
    ti, ri, vi = data.station_ephemeris()
    iss = dict(path=rows(ti[::3], ri[::3], vi[::3], ti[0], 2), start=str(data.utc(ti[0], 2026))[:19], angle=angle(ti[0], 2026))
    for case in tracking["cases"]:
        for key in ("q", "loglike", "hours", "grid"):
            case.pop(key, None)
    TARGET.parent.mkdir(exist_ok=True)
    TARGET.write_text(json.dumps(dict(
        near=near, cruise=cruise, mars=mars, burns=mission["burns"], window=mission["window"], iss=iss, forces=forces["cases"], sweep=forces["sweep"], daily=forces["daily"],
        tracking=dict(stations=tracking["stations"], cases=tracking["cases"], rounds=tracking["rounds"],
                      batch=[dict(day=a["day"], **{k: a["batch"][k] for k in ("nees", "rms_arc", "claimed_arc")}) for a in tracking["arcs"]])), separators=(",", ":")))
    print(TARGET, TARGET.stat().st_size // 1024, "kB")


if __name__ == "__main__":
    main()
