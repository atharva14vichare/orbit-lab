"""Study 2.  How much physics does an orbit prediction need?

    python -m research.forces

Each force model is fitted to the first day of NASA's trajectory of the space
station (positions every 12 minutes, least squares), then runs freely.  The miss
against NASA's file in the following days is the model's own error, because the
starting state is as good as that model allows.

NASA's file is itself a careful prediction, not a measurement.  The study says how
well a small code reproduces an operational one.
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from . import data
from .dynamics import Model
from .mission import RESULTS

DAY = 86400
BALLISTIC = 1.4 * 1209.70 / 477610 * 100         # Cd A / m from NASA's header, in 0.01 m2/kg
CASES = {
    "Point mass": dict(degree=0, bodies=False, drag=False),
    "+ Earth's bulge (J2)": dict(degree=2, bodies=False, drag=False),
    "+ gravity field 36 x 36": dict(degree=36, bodies=False, drag=False),
    "+ Sun and Moon": dict(degree=36, bodies=True, drag=False),
    "+ drag": dict(degree=36, bodies=True, drag=True),
}
SWEEP = [2, 4, 8, 12, 20, 28, 36, 50]


def axes(r, v):
    """Rows: radial, along-track, cross-track unit vectors."""
    a = r / np.linalg.norm(r, axis=-1, keepdims=True)
    c = np.cross(r, v)
    c = c / np.linalg.norm(c, axis=-1, keepdims=True)
    return np.stack([a, np.cross(c, a), c], axis=-2)


def fit(model, t, r, v, drag, iterations=6):
    """Least-squares start state (and ballistic coefficient) for a stretch of positions."""
    x = np.r_[r[0], v[0], BALLISTIC if drag else 0.0]
    n = 7 if drag else 6
    last = np.inf
    for _ in range(iterations):
        path, phi = model.with_partials(t[0], x, t)
        miss = (r - path[:, :3]).ravel()
        x[:n] += np.linalg.lstsq(phi[:, :3, :n].reshape(-1, n), miss, rcond=None)[0]
        rms = np.sqrt((miss**2).sum() / len(t))
        if abs(last - rms) < 1e-3 * rms:
            break
        last = rms
    return x


def run(job):
    label, settings, days = job
    t, r, v = data.station_ephemeris()
    model = Model(**settings)
    first = np.arange(0, np.searchsorted(t, t[0] + DAY) + 1, 3)
    x = fit(model, t[first], r[first], v[first], settings["drag"])
    keep = np.arange(0, np.searchsorted(t, t[0] + days * DAY) + 1, 3)
    keep = keep[t[keep] <= t[0] + days * DAY]
    path = model.propagate(t[0], x, t[keep])
    miss = np.einsum("kij,kj->ki", axes(r[keep], v[keep]), path[:, :3] - r[keep]) * 1e3
    size, when = np.linalg.norm(miss, axis=1), (t[keep] - t[0]) / DAY
    # largest miss within one orbit of the given day
    at = {str(d): float(size[(when > d - 0.066) & (when <= d)].max()) for d in (1, 2, 3, 5, 8, 14) if d <= days}
    return dict(label=label, settings=settings, ballistic=float(x[6] / 100), fit_rms=float(np.sqrt((size[when <= 1] ** 2).mean())),
                at=at, days=when.round(4).tolist(), miss=miss.round(2).tolist())


def one_day(day):
    """The ballistic coefficient that suits a single day of NASA's file.  Changes from day to day are changes
    of the air density in NASA's forecast relative to my fixed atmosphere."""
    t, r, v = data.station_ephemeris()
    a = np.searchsorted(t, t[0] + day * DAY)
    pick = np.arange(a, np.searchsorted(t, t[a] + DAY), 3)
    model = Model(degree=36)
    x = fit(model, t[pick], r[pick], v[pick], True)
    path = model.propagate(t[a], x, t[pick])
    return dict(day=day, ballistic=float(x[6] / 100), rms=float(np.sqrt(((path[:, :3] - r[pick]) ** 2).sum(1).mean()) * 1e3))


def local_agreement():
    """Miss after one 4-minute step from each of NASA's states, in mm (every 10th row)."""
    t, r, v = data.station_ephemeris()
    model = Model(degree=36)
    miss = [np.linalg.norm(model.propagate(t[i], np.r_[r[i], v[i], 0.275], [t[i + 1]])[0, :3] - r[i + 1]) for i in range(0, len(t) - 1, 10)]
    return float(np.median(miss) * 1e6), float(np.max(miss) * 1e6)


def main():
    workers = int(os.environ.get("ORBIT_WORKERS", 1))
    jobs = [(k, s, 14) for k, s in CASES.items()] + [(f"degree {n}", dict(degree=n, bodies=True, drag=True), 3) for n in SWEEP]
    with ProcessPoolExecutor(workers) as pool:
        done = list(pool.map(run, jobs))
        daily = list(pool.map(one_day, range(14)))
    step = local_agreement()
    for d in done:
        print(f"{d['label']:26s} fit {d['fit_rms']:10.1f} m   " + "  ".join(f"day {k}: {x / 1e3:9.3f} km" for k, x in d["at"].items())
              + f"   CdA/m {d['ballistic']:.5f}")
    print("one-step miss: median %.2f mm, worst %.2f mm" % step)
    print("CdA/m by day: " + " ".join(f"{d['ballistic']:.5f} ({d['rms']:.1f} m)" for d in daily))
    for d in done[len(CASES):]:
        d.pop("miss"), d.pop("days")
    (RESULTS / "forces.json").write_text(json.dumps(dict(cases=done[:len(CASES)], sweep=done[len(CASES):], nasa_ballistic=BALLISTIC / 100, daily=daily, one_step_mm=step)))


if __name__ == "__main__":
    sys.exit(main())
