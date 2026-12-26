"""Study 1.  What JPL's trajectory of the Mars Orbiter Mission says about its engine burns.

    python -m research.mission

Part A walks along the trajectory row by row.  Each row is propagated to the next
without thrust.  Where the prediction misses, the engine was on, or two pieces of
the file were joined.  A push of dv during a step of length h can move the craft by
about dv*h at most, so a larger position miss cannot be a burn and is called a seam.

Part B looks at the main burns every 20 seconds and reads the thrust, its direction and
the start and end directly from the path.

Part C solves Lambert's problem over the 2013 window and compares the best transfer
with the one that was flown.
"""
import datetime as dt
import json

import numpy as np
from scipy.integrate import solve_ivp

from . import data
from .dynamics import MU, MU_MOON, MU_SUN, RE, Gravity, Model, third_body
from .fetch_data import DATA

RESULTS = DATA.parent / "results"
MU_MARS, R_MARS, J2_MARS = 42828.3752, 3396.19, 1.96045e-3
PLANETS = dict(venus=324858.592, earth=398600.4418, mars=42828.3752, jupiter=126712764.1, saturn=37940584.8)
IST = dt.timedelta(hours=5.5)

# Reported by ISRO through the press: burn length in s, speed change in m/s, start in IST (None: no source found).
# Sources are listed in the README.
REPORTED = {"2013-11-06": (416, None, None), "2013-11-07": (570.6, None, None), "2013-11-08": (707, None, None),
            "2013-11-10": (None, 35, None), "2013-11-11": (303.8, 124.9, "05:03:50"), "2013-11-15": (243.5, None, None),
            "2013-11-30": (1329, 648, None), "2013-12-11": (40.5, None, "06:30"), "2014-06-11": (16, 1.577, None),
            "2014-09-24": (1388.67, 1099, "07:17:32")}


class NearEarth:
    step = 600

    def __init__(self):
        self.model = Model(degree=12, drag=False, year=2013, moon="moon_2013", sun="earth_sun")
        earth = data.curve("earth_sun")
        self.model.sun = lambda t: -earth(t)

    def __call__(self, t, r, v):
        return self.model.acceleration(t, r[:, None], v[:, None], 0)[:, 0]


class NearMars:
    step = 600
    pole = np.array([np.cos(np.radians(52.8865)) * np.cos(np.radians(317.681)),
                     np.cos(np.radians(52.8865)) * np.sin(np.radians(317.681)), np.sin(np.radians(52.8865))])

    def __init__(self):
        self.mars = data.curve("mars_sun")

    def __call__(self, t, r, v):
        R = np.linalg.norm(r)
        s = r @ self.pole / R
        j2 = -1.5 * J2_MARS * MU_MARS * R_MARS**2 / R**4 * ((1 - 5 * s * s) * r / R + 2 * s * self.pole)
        return -MU_MARS * r / R**3 + j2 + third_body(r[:, None], -self.mars(t), MU_SUN)[:, 0]


class Cruise:
    step = 21600

    def __init__(self, light=0.0):
        self.curves = {k: data.curve(k + "_sun") for k in PLANETS}
        self.moon = data.curve("moon_2013")
        self.light = light                       # sunlight pressure as a fraction of the Sun's gravity

    def __call__(self, t, r, v):
        a = -MU_SUN * (1 - self.light) * r / np.linalg.norm(r) ** 3
        where = {k: c(t) for k, c in self.curves.items()}
        for q, mu in [(where[k], mu) for k, mu in PLANETS.items()] + [(where["earth"] + self.moon(t), MU_MOON)]:
            a = a + third_body(r[:, None], q, mu)[:, 0]
        return a


def coast(force, t0, r, v, times, tol=1e-11):
    y = solve_ivp(lambda t, y: np.r_[y[3:], force(t, y[:3], y[3:])], (t0, times[-1]), np.r_[r, v], "DOP853", times,
                  rtol=tol, atol=np.repeat([1e-6, 1e-9], 3)).y.T
    return y


def scan(force, name, floor, mu=0.0):
    """Misses of a coasting prediction from each row to the next, grouped into events."""
    t, r, v = data.horizons(name)
    miss = np.array([coast(force, t[i], r[i], v[i], [t[i + 1]])[0] - np.r_[r[i + 1], v[i + 1]] for i in range(len(t) - 1)])
    dp, dv = np.linalg.norm(miss[:, :3], axis=1), np.linalg.norm(miss[:, 3:], axis=1)
    hits = np.where(dv > floor)[0]
    h = np.diff(t)[hits]
    # gravity bends neighbouring paths apart, which stretches the bound near a planet
    stretch = 1.05 + mu * h**2 / np.minimum(np.linalg.norm(r[hits], axis=1), np.linalg.norm(r[hits + 1], axis=1)) ** 3
    seam = dp[hits] > stretch * dv[hits] * h
    events = []
    for i, s in zip(hits, seam):
        if events and not s and not events[-1]["seam"] and i == events[-1]["last"] + 1:
            events[-1]["last"] = int(i)
        else:
            events.append(dict(first=int(i), last=int(i), seam=bool(s)))
    for e in events:
        part = slice(e["first"], e["last"] + 1)
        e.update(time=str(data.utc(t[e["first"]]))[:16], miss_km=float(dp[part].max()), jump=float(dv[part].sum() * 1e3))
    return events, dict(rows=len(t), median_mm_s=float(np.median(dv) * 1e6), median_m=float(np.median(dp) * 1e3))


def measure_burn(force, name, mu):
    """Thrust through a burn, read directly from positions 20 seconds apart.

    Over a short step a steady push a moves the craft by a h^2/2 and changes its speed by a h, apart from a
    small correction for the change of gravity across the step, h^2/6 times the gravity gradient.
    The first and last steps are only partly under thrust.  Their share gives the start and the end.
    """
    t, r, v = data.horizons(name)
    h = np.diff(t)
    acc, shift = np.empty((len(h), 3)), np.empty(len(h))
    for i in range(len(h)):
        y = coast(force, t[i], r[i], v[i], [t[i + 1]])[0]
        u = r[i] / np.linalg.norm(r[i])
        tide = mu / np.linalg.norm(r[i]) ** 3 * (3 * np.outer(u, u) - np.eye(3))
        acc[i] = np.linalg.solve(np.eye(3) + tide * h[i] ** 2 / 6, v[i + 1] - y[3:]) / h[i] * 1e3          # m/s2
        shift[i] = np.linalg.norm(r[i + 1] - y[:3]) * 1e3
    a = np.linalg.norm(acc, axis=1)
    seam = (a > 1e-4) & (shift > 1.3 * a * h**2)
    on = np.where((a > 0.02) & ~seam)[0]
    first, last = on[0], on[-1]
    full = np.arange(first + 1, last)                                   # steps with the engine on throughout
    middle = (t[:-1] + t[1:]) / 2
    # 1/a grows as the tank empties: d(1/a)/dt = -1/(exhaust speed), if the thrust is steady
    line = np.polyfit(middle[full] - t[0], 1 / a[full], 1 if len(full) < 30 else 2)
    edge = lambda k: a[k] * h[k] * np.polyval(line, middle[k] - t[0])      # seconds of thrust in an outer step
    head, tail = min(edge(first), h[first]), min(edge(last), h[last])
    start, end = t[first + 1] - head, t[last] + tail
    slope = np.polyfit(middle[full], 1 / a[full], 1)[0] if len(full) > 2 else np.nan
    dv = float((a[on] * h[on]).sum())
    ahead = v[:-1] / np.linalg.norm(v[:-1], axis=1)[:, None]
    off = np.degrees(np.arccos(np.clip(np.abs((acc * ahead).sum(1) / a), 0, 1)))[full]
    out = dict(start=str(data.utc(start))[:19], start_ist=str(data.utc(start) + IST)[:19], length=float(end - start), dv=dv,
               off_track=float(np.average(off)) if len(off) else None, seams=[dict(time=str(data.utc(t[k]))[:16], km=float(shift[k] / 1e3)) for k in np.where(seam)[0]],
               profile=[[float(middle[k] - start), float(a[k])] for k in full])
    if len(full) > 2:
        out["exhaust"] = float(-1 / slope)
        # with the exhaust speed of the departure burn, how did the thrust change from first to last full step?
        spent = float((a[full] * h[full]).sum() - (a[full[0]] * h[full[0]] + a[full[-1]] * h[full[-1]]) / 2)
        out["spent"], out["ratio"] = spent, float(a[full[-1]] / a[full[0]])
    return out


def orbit(r, v, mu, radius):
    energy = v @ v / 2 - mu / np.linalg.norm(r)
    h = np.cross(r, v)
    e = np.sqrt(max(0, 1 + 2 * energy * (h @ h) / mu**2))
    a = -mu / (2 * energy)
    return dict(perigee=float(a * (1 - e) - radius), apogee=float(a * (1 + e) - radius) if e < 1 else None,
                e=float(e), c3=float(2 * energy))


# ---------- Lambert ----------

def stumpff(z):
    c, s = np.empty_like(z), np.empty_like(z)
    p, n = z > 1e-6, z < -1e-6
    o = ~(p | n)
    q = np.sqrt(z[p]); c[p], s[p] = (1 - np.cos(q)) / z[p], (q - np.sin(q)) / q**3
    q = np.sqrt(-z[n]); c[n], s[n] = (np.cosh(q) - 1) / -z[n], (np.sinh(q) - q) / q**3
    c[o], s[o] = 0.5 - z[o] / 24, 1 / 6 - z[o] / 120
    return c, s


def lambert(r1, r2, tof, mu=MU_SUN):
    """Velocities at both ends, prograde, less than one turn.  Arrays (K, 3); universal variables with bisection."""
    n1, n2 = np.linalg.norm(r1, axis=1), np.linalg.norm(r2, axis=1)
    cos = (r1 * r2).sum(1) / (n1 * n2)
    swap = np.cross(r1, r2)[:, 2] < 0                    # the short way would be backwards
    A = np.where(swap, -1, 1) * np.sqrt(n1 * n2 * (1 + cos))
    lo, hi = np.full_like(n1, -4 * np.pi**2), np.full_like(n1, 4 * np.pi**2 - 1e-9)
    for _ in range(60):
        z = (lo + hi) / 2
        c, s = stumpff(z)
        y = n1 + n2 + A * (z * s - 1) / np.sqrt(c)
        short = y < 0
        x = np.sqrt(np.maximum(y, 0) / c)
        early = short | ((x**3 * s + A * np.sqrt(np.maximum(y, 0))) / np.sqrt(mu) < tof)
        lo, hi = np.where(early, z, lo), np.where(early, hi, z)
    f, g, gd = 1 - y / n1, A * np.sqrt(y / mu), 1 - y / n2
    return (r2 - f[:, None] * r1) / g[:, None], (gd[:, None] * r2 - r1) / g[:, None]


def window():
    """Cost of every departure and arrival day, from the parking orbit MOM had to the Mars orbit it reached."""
    earth, mars = data.curve("earth_sun"), data.curve("mars_sun")
    leave = np.array([data.tt(dt.datetime(2013, 10, 15) + dt.timedelta(days=int(k))) for k in range(0, 91)])
    arrive = np.array([data.tt(dt.datetime(2014, 7, 1) + dt.timedelta(days=2 * int(k))) for k in range(0, 106)])
    L, A = [x.ravel() for x in np.meshgrid(leave, arrive, indexing="ij")]
    v1, v2 = lambert(earth(L), mars(A), A - L)
    c3 = ((v1 - earth(L, 1)) ** 2).sum(1)
    vinf = np.linalg.norm(v2 - mars(A, 1), axis=1)
    rp, ra = RE + 250, RE + 190_800
    tmi = np.sqrt(c3 + 2 * MU / rp) - np.sqrt(2 * MU / rp - 2 * MU / (rp + ra))
    rp, ra = R_MARS + 421.7, R_MARS + 76_993.6
    moi = np.sqrt(vinf**2 + 2 * MU_MARS / rp) - np.sqrt(2 * MU_MARS / rp - 2 * MU_MARS / (rp + ra))
    shape = len(leave), len(arrive)
    return leave, arrive, *(q.reshape(shape) for q in (c3, vinf, tmi * 1e3, moi * 1e3))


def main():
    RESULTS.mkdir(exist_ok=True)
    out = {}
    earth_force = NearEarth()
    print("Part A: scanning", flush=True)
    near, near_q = scan(earth_force, "mom_earth", 4e-4, MU)
    # Sunlight pressure: the value that removes the steady radial miss before the June correction.
    # After it the file holds a different, less smooth solution whose small forces are not directed away from the Sun.
    t, r, v = data.horizons("mom_sun")
    plain = Cruise()
    june = np.searchsorted(t, data.tt(dt.datetime(2014, 6, 11)))
    pick = np.arange(60, june - 4, 25)
    push = [-(coast(plain, t[i], r[i], v[i], [t[i + 1]], 1e-12)[0][3:] - v[i + 1]) @ r[i] / np.linalg.norm(r[i]) / 21600
            * np.linalg.norm(r[i]) ** 2 / MU_SUN for i in pick]
    light = float(np.median(push))
    spread = float(np.std(push) / light)
    cruise_force = Cruise(light)
    cruise, cruise_q = scan(cruise_force, "mom_sun", 4e-5)
    mars_force = NearMars()
    mars, mars_q = scan(mars_force, "mom_mars", 2e-4, MU_MARS)
    out["quality"] = dict(earth=near_q, cruise=cruise_q, mars=mars_q)
    out["light"] = dict(fraction=light, spread=spread, area_over_mass=light * MU_SUN * 1e9 / (4.56e-6 * 1.495978707e11**2))
    for label, ev in (("Earth", near), ("cruise", cruise), ("Mars", mars)):
        for e in ev:
            print(f"  {label:7s}{e['time']}  {'seam' if e['seam'] else 'burn'}  jump {e['jump']:9.4f} m/s  miss {e['miss_km']:.3f} km")

    print("Part B: measuring burns")
    burns = []
    for k in range(1, 9):
        mars_burn = k == 8
        mu, radius = (MU_MARS, R_MARS) if mars_burn else (MU, 6378.137)
        name = f"burn_{k}"
        b = measure_burn(mars_force if mars_burn else earth_force, name, mu)
        T, Rr, Vv = data.horizons(name)
        b["before"], b["after"] = orbit(Rr[0], Vv[0], mu, radius), orbit(Rr[-1], Vv[-1], mu, radius)
        b["body"], b["reported"] = ("Mars" if mars_burn else "Earth"), REPORTED.get(b["start"][:10])
        burns.append(b)
    exhaust = burns[6]["exhaust"]
    for b in burns:
        if "ratio" in b:
            b["thrust_change"] = b["ratio"] * float(np.exp(-b["spent"] / exhaust)) - 1
        print(f"  {b['start']} UTC {b['length']:7.1f} s {b['dv']:8.2f} m/s  off track {b['off_track']:.1f} deg  exhaust {b.get('exhaust', 0):7.0f} m/s  "
              f"thrust change {b.get('thrust_change', 0):+.3f}  seams {b['seams']}  reported {b['reported']}", flush=True)
    # Cruise corrections are short, so an instant push is enough: where do the paths before and after meet?
    for e in cruise:
        if e["seam"]:
            continue
        i, j = e["first"], e["last"] + 1
        when = np.linspace(t[i], t[j], 721)
        a = coast(cruise_force, t[i], r[i], v[i], when, 1e-12)
        b = coast(cruise_force, t[j], r[j], v[j], when[::-1], 1e-12)[::-1]
        k = int(np.argmin(np.linalg.norm(a[:, :3] - b[:, :3], axis=1)))
        dv = b[k, 3:] - a[k, 3:]
        burns.append(dict(start=str(data.utc(when[k]))[:19], start_ist=str(data.utc(when[k]) + IST)[:19], length=None,
                          dv=float(np.linalg.norm(dv) * 1e3), miss_m=float(np.linalg.norm(a[k, :3] - b[k, :3]) * 1e3),
                          body="Sun", reported=REPORTED.get(str(data.utc(when[k]))[:10])))
        print("  ", burns[-1])
    out["burns"], out["events"] = burns, dict(earth=near, cruise=cruise, mars=mars)

    print("Part C: launch window")
    leave, arrive, c3, vinf, tmi, moi = window()
    total = tmi + moi
    best = np.unravel_index(np.nanargmin(total), total.shape)
    te, re_, ve = data.horizons("mom_earth")
    flown = orbit(re_[-60], ve[-60], MU, 6378.137)["c3"]
    tm, rm, vm = data.horizons("mom_mars")
    k = np.searchsorted(tm, data.tt(dt.datetime(2014, 9, 23, 12)))
    flown_vinf = orbit(rm[k], vm[k], MU_MARS, R_MARS)["c3"] ** 0.5
    i = int(np.argmin(abs(leave - data.tt(dt.datetime(2013, 12, 1))))); j = int(np.argmin(abs(arrive - data.tt(dt.datetime(2014, 9, 24)))))
    day = lambda x: str(data.utc(x))[:10]
    out["window"] = dict(leave=[day(x) for x in leave], arrive=[day(x) for x in arrive],
                         total=np.where(total > 5000, None, np.round(total, 1)).tolist(),
                         best=dict(leave=day(leave[best[0]]), arrive=day(arrive[best[1]]), total=float(total[best]), c3=float(c3[best]), vinf=float(vinf[best])),
                         lambert_same_dates=dict(leave=day(leave[i]), arrive=day(arrive[j]), total=float(total[i, j]), c3=float(c3[i, j]), vinf=float(vinf[i, j])),
                         flown=dict(c3=flown, vinf=float(flown_vinf)))
    print({k: v for k, v in out["window"].items() if k not in ("leave", "arrive", "total")})
    (RESULTS / "mission.json").write_text(json.dumps(out))


if __name__ == "__main__":
    main()
