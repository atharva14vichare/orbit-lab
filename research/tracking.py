"""Study 3.  Orbit determination from noisy tracking, and whether its error bars can be trusted.

    python -m research.tracking

Ground stations (ISRO's tracking network, positions rounded) measure range and range rate to a satellite
that follows NASA's trajectory of the space station.  The estimators only know my
own force model, so they face a real model error, as they would in operations.
The measurements are simulated: 10 m and 5 mm/s noise, every 20 s above 10 degrees.

Two estimators:
  batch   weighted least squares over the whole arc; its covariance knows only about noise
  filter  a Kalman filter and backward smoother, linearised about the batch orbit.  Its physics may be wrong in
          two ways: random accelerations of strength q, and a drag coefficient that wanders with strength d

q and d are chosen from the measurements alone, by maximum likelihood of the
filter's innovations.  The truth is used only afterwards, to test the claimed covariance
with the normalised error squared (NEES), which should average 6 for 6 numbers.
"""
import datetime as dt
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import chi2

from . import data
from .dynamics import OMEGA, Frame, Model
from .forces import BALLISTIC, axes
from .mission import RESULTS

STATIONS = {"Bengaluru": (13.03, 77.51), "Lucknow": (26.91, 80.96), "Thiruvananthapuram": (8.53, 76.87),
            "Port Blair": (11.62, 92.73), "Mauritius": (-20.35, 57.53), "Brunei": (4.89, 114.95), "Biak": (-1.18, 136.10)}
SIGMA = np.array([0.010, 5e-6])                 # km, km/s
MASK, STEP, ARC, AFTER = 10.0, 20.0, 1.0, 1.0       # degrees, s, days, days
CASES = {"full model": dict(degree=36), "gravity cut at 12": dict(degree=12), "no drag": dict(degree=36, drag=False)}
Q = np.logspace(-20, -11, 28)                       # km2/s3
# (q, d) pairs tried on every arc.  d = 1e-8 lets the coefficient wander by 0.03, about a tenth of itself, in a day.
TRY = [(q, d) for q in (0, 1e-20, 1e-19, 3e-19, 1e-18, 3e-18, 1e-17) for d in (0, 1e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6)]
DRAWS = 20
RUNS = 200
SETTLE = 30                                         # rows (6 hours) before the filter is judged
ARC_DAYS = [0, 2, 4, 6, 8, 10, 12]                  # separate arcs for the full model


def station_vectors():
    out = []
    for lat, lon in STATIONS.values():
        a, b = np.radians([lat, lon])
        e2 = 2 / 298.257223563 - 1 / 298.257223563**2
        n = 6378.137 / np.sqrt(1 - e2 * np.sin(a) ** 2)
        out.append(([n * np.cos(a) * np.cos(b), n * np.cos(a) * np.sin(b), n * (1 - e2) * np.sin(a)],
                    [np.cos(a) * np.cos(b), np.cos(a) * np.sin(b), np.sin(a)]))
    return np.array(out)


class Truth:
    """NASA's trajectory between its 4-minute rows: Hermite interpolation through 4 rows of position and velocity."""

    def __init__(self):
        self.t, self.r, self.v = data.station_ephemeris()

    def __call__(self, when, skip=1):
        T, R, W = self.t[::skip], self.r[::skip], self.v[::skip]
        out = np.empty((len(when), 6))
        for k, s in enumerate(when):
            i = int(np.clip(np.searchsorted(T, s) - 2, 0, len(T) - 4))
            x, h = (T[i:i + 4] - s) / (240.0 * skip), 240.0 * skip
            slope = np.hstack([np.zeros((4, 1)), np.vander(x, 7, True) * np.arange(1, 8)])
            A = np.vstack([np.vander(x, 8, True), slope])
            c = np.linalg.solve(A, np.vstack([R[i:i + 4], W[i:i + 4] * h]))
            out[k] = np.r_[c[0], c[1] / h]
        return out


def observe(state, E, place):
    """Range and range rate of a state (6,), and their derivatives."""
    site = E.T @ place
    d = state[:3] - site
    w = state[3:6] - OMEGA * np.array([-site[1], site[0], 0])
    rho = np.linalg.norm(d)
    u = d / rho
    rate = u @ w
    H = np.zeros((2, 7))
    H[0, :3], H[1, :3], H[1, 3:6] = u, (w - rate * u) / rho, u
    return np.array([rho, rate]), H


def schedule(truth, frame, t0):
    """(time, station) of every measurement."""
    sites = station_vectors()
    when = np.arange(t0, t0 + ARC * 86400 + 1, STEP)
    states = truth(when)
    plan = []
    for s, x in zip(when, states):
        E = frame(s)
        body = E @ x[:3]
        for k, (place, up) in enumerate(sites):
            d = body - place
            if d @ up / np.linalg.norm(d) > np.sin(np.radians(MASK)):
                plan.append((s, k, x))
    return plan


def process_noise(dt_, q, d=0.0):
    """Covariance added over a gap of at most a minute: white acceleration of strength q (km2/s3)
    and a random walk of the ballistic coefficient of strength d ((0.01 m2/kg)2/s)."""
    I = np.eye(3)
    G = np.zeros((7, 7))
    G[:3, :3], G[:3, 3:6], G[3:6, :3], G[3:6, 3:6] = I * dt_**3 / 3, I * dt_**2 / 2, I * dt_**2 / 2, I * dt_
    G *= q
    G[6, 6] = d * dt_
    return G


def study(item):
    label, settings, day, choice = item
    truth, frame = Truth(), Frame()
    sites = station_vectors()
    t0 = truth.t[np.searchsorted(truth.t, truth.t[0] + day * 86400)]
    begin = np.searchsorted(truth.t, t0)
    plan = schedule(truth, frame, t0)
    grid = truth.t[(truth.t >= t0) & (truth.t <= t0 + (ARC + AFTER) * 86400)][::3]
    meas = np.array([p[0] for p in plan])
    times = np.unique(np.r_[grid, meas, np.arange(t0, t0 + ARC * 86400, 60.0)])
    model = Model(**settings)
    drag = settings.get("drag", True)
    n = 7 if drag else 6
    clean = np.array([observe(x, frame(s), sites[k][0])[0] for s, k, x in plan])
    rng = np.random.default_rng(11)
    noise = rng.normal(size=(RUNS, len(plan), 2)) * SIGMA

    # --- batch, solved fully for the first noise draw
    x = np.r_[truth.r[begin], truth.v[begin], BALLISTIC if drag else 0.0]
    x[:3] += [0.8, -0.5, 0.6]; x[3:6] += [5e-4, 4e-4, -6e-4]           # a poor first guess
    um = np.unique(meas)
    for _ in range(6):
        path, phi = model.with_partials(t0, x, um)
        res, H = [], []
        for (s, k, _), z in zip(plan, clean + noise[0]):
            j = np.searchsorted(um, s)
            h, D = observe(path[j], frame(s), sites[k][0])
            res.append((z - h) / SIGMA); H.append((D @ phi[j])[:, :n] / SIGMA[:, None])
        H, res = np.concatenate(H), np.concatenate(res)
        step = np.linalg.lstsq(H, res, rcond=None)[0]
        x[:n] += step
        if np.linalg.norm(step[:3]) < 1e-6:
            break
    path, phi = model.with_partials(t0, x, times)
    index = np.searchsorted(times, meas)
    grid_i = np.searchsorted(times, grid)
    true_grid = np.hstack([truth.r, truth.v])[np.searchsorted(truth.t, grid)]
    H, pred = [], []
    for (s, k, _), j in zip(plan, index):
        h, D = observe(path[j], frame(s), sites[k][0])
        pred.append(h); H.append(D)
    H, pred = np.array(H), np.array(pred)
    # every other draw is one linear step away from this solution
    B = (H @ phi[index])[:, :, :n].reshape(-1, n) / np.tile(SIGMA, len(plan))[:, None]
    P0 = np.linalg.inv(B.T @ B)
    dz = (clean + noise - pred).reshape(RUNS, -1) / np.tile(SIGMA, len(plan))
    dx = dz @ B @ P0
    chi = ((dz - dx @ B.T) ** 2).sum(1) / (dz.shape[1] - n)
    F = phi[grid_i][:, :6, :n]
    err = path[grid_i, :6] + np.einsum("gij,rj->rgi", F, dx) - true_grid           # runs, times, 6
    cov = np.einsum("gij,jk,glk->gil", F, P0, F)
    arc = grid <= t0 + ARC * 86400
    A = axes(true_grid[:, :3], true_grid[:, 3:])

    def summary(err, cov):
        """Actual rms and claimed sigma of position (m), and mean NEES of position and velocity.
        cov may have a leading axis only over time."""
        good = np.linalg.inv(cov)
        nees = np.einsum("rgi,gij,rgj->rg", err, good, err)
        return dict(rms=(np.sqrt((err[..., :3] ** 2).sum(-1).mean(0)) * 1e3).round(3).tolist(),
                    claimed=(np.sqrt(np.trace(cov[:, :3, :3], axis1=1, axis2=2)) * 1e3).round(3).tolist(), nees=nees)

    # --- filter and smoother about that orbit.  Chain of transitions between all times in the arc.
    chain = np.where(times <= t0 + ARC * 86400)[0]
    inv0 = np.linalg.inv(phi[chain])
    step_phi = np.array([phi[chain[k + 1]] @ inv0[k] for k in range(len(chain) - 1)])
    if not drag:
        step_phi[:, :, 6] = 0; step_phi[:, 6, 6] = 1
    by_time = {}
    for m, j in enumerate(index):
        by_time.setdefault(int(j), []).append(m)
    start = np.diag([1.0] * 3 + [1e-3] * 3 + [0.3 if drag else 1e-9]) ** 2
    gridset = [k for k, j in enumerate(chain) if j in set(grid_i.tolist())]

    def kalman(q, draws, smooth=False, d=0.0):
        X, P = np.zeros((7, len(draws))), start.copy()
        like, Xf, Pf, Xp, Pp = np.zeros(len(draws)), [], [], [], []
        nis = []
        for k, j in enumerate(chain):
            if k:
                gap = times[j] - times[chain[k - 1]]
                X, P = step_phi[k - 1] @ X, step_phi[k - 1] @ P @ step_phi[k - 1].T + process_noise(gap, q, d)
            if smooth:
                Xp.append(X); Pp.append(P)
            for m in by_time.get(j, ()):
                h = H[m]
                S = h @ P @ h.T + np.diag(SIGMA**2)
                y = (clean[m] + draws[:, m] - pred[m]).T - h @ X
                Si = np.linalg.inv(S)
                d2 = (y * (Si @ y)).sum(0)
                like -= 0.5 * (d2 + np.log(np.linalg.det(S)))
                nis.append(d2)
                K = P @ h.T @ Si
                X = X + K @ y
                U = np.eye(7) - K @ h
                P = U @ P @ U.T + K @ np.diag(SIGMA**2) @ K.T
            if smooth:
                Xf.append(X); Pf.append(P)
        if not smooth:
            return like, np.mean(nis)
        # Rauch-Tung-Striebel pass backwards
        Xs, Ps = [None] * len(chain), [None] * len(chain)
        Xs[-1], Ps[-1] = Xf[-1], Pf[-1]
        for k in range(len(chain) - 2, -1, -1):
            G = np.linalg.solve(Pp[k + 1] + np.eye(7) * 1e-24, step_phi[k] @ Pf[k]).T
            Xs[k] = Xf[k] + G @ (Xs[k + 1] - Xp[k + 1])
            Ps[k] = Pf[k] + G @ (Ps[k + 1] - Pp[k + 1]) @ G.T
        return (np.array(Xf), np.array(Pf)), (np.array(Xs), np.array(Ps)), np.mean(nis)

    if choice:                                     # second round: only judge the noise strengths chosen by the other arcs
        out = {}
        forward, smoothed, nis = kalman(choice[0], noise, True, choice[1])
        for name, (X, P) in (("filter", forward), ("smoother", smoothed)):
            here = chain[gridset]
            e = path[here, :6][None] + X[gridset][:, :6].transpose(2, 0, 1) - true_grid[np.searchsorted(grid_i, here)][None]
            C = P[gridset][:, :6, :6]
            e, C = (e[:, SETTLE:], C[SETTLE:]) if name == "filter" else (e, C)
            nees = np.einsum("rgi,gij,rgj->rg", e, np.linalg.inv(C), e)
            out[name] = dict(nees=float(nees.mean()), inside95=float((nees < chi2.ppf(0.95, 6)).mean()),
                             rms=float(np.sqrt((e[..., :3] ** 2).sum(-1).mean()) * 1e3),
                             claimed=float(np.sqrt(np.trace(C[:, :3, :3], axis1=1, axis2=2).mean()) * 1e3))
        return dict(day=day, q=choice[0], d=choice[1], nis=float(nis), **out)
    likes = np.array([kalman(q, noise[:1])[0][0] for q in Q])
    best = int(np.argmax(likes))
    forward, smoothed, nis = kalman(Q[best], noise, True)
    here = chain[gridset]
    g_in = np.searchsorted(grid_i, here)

    def on_grid(X, P):
        e = path[here, :6][None] + X[gridset][:, :6].transpose(2, 0, 1) - true_grid[g_in][None]
        return e, P[gridset][:, :6, :6]

    result = dict(label=label, day=day, settings=settings, measurements=len(plan) * 2, passes=int((np.diff(meas) > 600).sum() + 1),
                  hours=((grid - t0) / 3600).round(4).tolist(), arc_hours=ARC * 24,
                  q=Q.tolist(), loglike=(likes - likes.max()).tolist(), best_q=float(Q[best]), nis=float(nis), chi2=float(chi.mean()))
    b = summary(err, cov)
    in_arc = np.where(arc)[0]
    pack = {"batch": (b, b["nees"][:, in_arc])}
    for name, (X, P) in (("filter", forward), ("smoother", smoothed)):
        s = summary(*on_grid(X, P))
        pack[name] = (s, s["nees"][:, SETTLE:] if name == "filter" else s["nees"])
    for name, (s, nees) in pack.items():
        s.pop("nees")
        s["nees"] = float(nees.mean()); s["nees_median"] = float(np.median(nees)); s["inside95"] = float((nees < chi2.ppf(0.95, 6)).mean())
        s["rms_arc"] = float(np.sqrt(np.mean(np.square(np.array(s["rms"])[:len(in_arc)][SETTLE if name == "filter" else 0:]))))
        s["claimed_arc"] = float(np.sqrt(np.mean(np.square(np.array(s["claimed"])[:len(in_arc)][SETTLE if name == "filter" else 0:]))))
        result[name] = s
    # the same test for every q near the plausible range, so that one q can be chosen for all arcs together
    if label == "full model":
        result["grid"] = [dict(q=q, d=d, loglike=float(kalman(q, noise[:DRAWS], d=d)[0].mean())) for q, d in TRY]
    # for the viewer: one run of the filter, error and covariance in radial / along / cross axes, metres
    e, P = on_grid(*forward)
    Ag = A[g_in]
    result["view"] = dict(hours=((times[here] - t0) / 3600).round(4).tolist(), position=true_grid[g_in][:, :6].round(5).tolist(),
                          error=(np.einsum("gij,gj->gi", Ag, e[0][:, :3]) * 1e3).round(2).tolist(),
                          sigma=(np.sqrt(np.einsum("gij,gjk,gik->gi", Ag, P[:, :3, :3], Ag)) * 1e3).round(2).tolist())
    result["contacts"] = [[round((s - t0) / 3600, 4), k] for s, k, _ in plan]
    return result


def best_of(like):
    return TRY[int(np.argmax(like))]


def main():
    truth = Truth()
    mid = truth.t[4:300:2] + 0.0
    check = truth(mid + 240, skip=2) - np.hstack([truth.r, truth.v])[np.searchsorted(truth.t, mid + 240)]
    print(f"interpolation with half the rows misses by {np.abs(check[:, :3]).max() * 1e3:.2f} m at most; the full table is about 2^8 times better")
    full = CASES["full model"]
    jobs = [(k, c, 0, None) for k, c in CASES.items()] + [("full model", full, d, None) for d in ARC_DAYS[1:]]
    with ProcessPoolExecutor(int(os.environ.get("ORBIT_WORKERS", 1))) as pool:
        out = []
        for d in pool.map(study, jobs):
            out.append(d)
            print(f"{d['label']}, day {d['day']}: {d['measurements']} numbers in {d['passes']} passes, chi2 {d['chi2']:.2f}, best q {d['best_q']:.1e}, NIS {d['nis']:.2f}")
            for k in ("batch", "filter", "smoother"):
                print(f"   {k:9s} actual {d[k]['rms_arc']:8.2f} m  claimed {d[k]['claimed_arc']:8.2f} m  NEES {d[k]['nees']:10.2f} (want 6)  inside 95%: {d[k]['inside95']:.2f}", flush=True)
        arcs = [out[0]] + out[len(CASES):]
        # Each arc is judged with the strengths the other arcs prefer, so no arc helps to choose its own error bars.
        like = np.array([[row["loglike"] for row in d["grid"]] for d in arcs])
        no_drift = np.array([d == 0 for _, d in TRY])
        rounds = {}
        for name, allowed in (("random kicks", no_drift), ("kicks and drifting drag", np.ones(len(TRY), bool))):
            table = np.where(allowed, like, -np.inf)
            picks = [best_of(np.delete(table, k, 0).sum(0)) for k in range(len(arcs))]
            rounds[name] = list(pool.map(study, [("full model", full, d["day"], c) for d, c in zip(arcs, picks)]))
            print(f"{name}: summed log-likelihood {table.sum(0).max():.1f} at (q, d) = {best_of(table.sum(0))}")
            for row in rounds[name]:
                print(f"  day {row['day']:2d} q {row['q']:.0e} d {row['d']:.0e}  " + "  ".join(
                    f"{n}: actual {row[n]['rms']:.2f} claimed {row[n]['claimed']:.2f} NEES {row[n]['nees']:.2f} inside {row[n]['inside95']:.2f}" for n in ("filter", "smoother")), flush=True)
    print("batch one day after the arc: actual", out[0]["batch"]["rms"][-1], "claimed", out[0]["batch"]["claimed"][-1])
    slim = [{k: v for k, v in d.items() if k not in ("view", "contacts", "hours")} for d in arcs]
    (RESULTS / "tracking.json").write_text(json.dumps(dict(rounds=rounds, stations={k: list(v) for k, v in STATIONS.items()}, sigma=[10, 5],
                                                           cases=out[:len(CASES)], arcs=slim)))


if __name__ == "__main__":
    main()
