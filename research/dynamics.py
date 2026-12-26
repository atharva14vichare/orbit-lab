"""Motion of a satellite near the Earth.

Forces: EGM96 gravity to a chosen degree and order, the Sun and the Moon as point
masses (JPL positions), and drag in a Harris-Priester atmosphere that turns with
the Earth.  Not included: solid tides, relativity, sunlight pressure and polar
motion.  For the space station each of these is far below the drag error.

Every routine works on many states at once (arrays of shape (3, K)).  That makes
the finite-difference state transition matrices cheap.
"""
import numpy as np
from scipy.integrate import solve_ivp

from . import data

MU, RE = 398600.4415, 6378.1363                       # EGM96, km
MU_SUN, MU_MOON = 132712440041.94, 4902.800118
OMEGA = 7.292115146706979e-5
TOL = 1e-12                  # integrator tolerance: 6 cm of error after a day.  1e-10 gives 5.6 m.
ARCSEC = np.pi / 648000

# Harris-Priester table for mean solar activity: height (km), night and day density (kg/m3).
# Values as tabulated in Montenbruck & Gill (2000) and in Orekit.
HP = np.array("""200 2.557e-10 3.162e-10  220 1.341e-10 1.853e-10  240 7.488e-11 1.157e-10  260 4.403e-11 7.555e-11
280 2.697e-11 5.095e-11  300 1.708e-11 3.526e-11  320 1.099e-11 2.511e-11  340 7.214e-12 1.819e-11
360 4.824e-12 1.337e-11  380 3.274e-12 9.955e-12  400 2.249e-12 7.492e-12  420 1.558e-12 5.684e-12
440 1.091e-12 4.355e-12  460 7.701e-13 3.362e-12  480 5.474e-13 2.612e-12  500 3.916e-13 2.042e-12
540 2.042e-13 1.267e-12  580 1.092e-13 7.997e-13  620 6.012e-14 5.123e-13  700 2.043e-14 2.185e-13""".split(),
              float).reshape(-1, 3)


def rx(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[1, 0, 0], [0, c, s], [0, -s, c]])


def rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def ry(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, 0, -s], [0, 1, 0], [s, 0, c]])


def precession_nutation(t):
    """Turns J2000 into the true equator of date (IAU 1976 precession, the largest IAU 1980 nutation terms)."""
    T = t / 86400 / 36525
    P = (rz(-(2306.2181 * T + 1.09468 * T**2) * ARCSEC) @ ry((2004.3109 * T - 0.42665 * T**2) * ARCSEC)
         @ rz(-(2306.2181 * T + 0.30188 * T**2) * ARCSEC))
    d = np.radians
    node, ls, lm = d(125.04452 - 1934.136261 * T), d(280.4665 + 36000.7698 * T), d(218.3165 + 481267.8813 * T)
    dpsi = (-17.1996 * np.sin(node) - 1.3187 * np.sin(2 * ls) - 0.2274 * np.sin(2 * lm) + 0.2062 * np.sin(2 * node)
            + 0.1426 * np.sin(d(357.5291 + 35999.0503 * T)) + 0.0712 * np.sin(d(134.9634 + 477198.8675 * T))) * ARCSEC
    deps = (9.2025 * np.cos(node) + 0.5736 * np.cos(2 * ls) + 0.0977 * np.cos(2 * lm) - 0.0895 * np.cos(2 * node)) * ARCSEC
    eps = d(23.43929111 - 0.0130042 * T)
    return rx(-eps - deps) @ rz(-dpsi) @ rx(eps) @ P, dpsi * np.cos(eps)


class Frame:
    """J2000 to Earth-fixed.  Precession and nutation are held fixed for a day and refreshed."""

    def __init__(self, year=2026):
        self.year, self.cache = year, {}
        self.mjd, self.dut1 = data.ut1_table()

    def __call__(self, t):
        day = int(t // 21600)
        if day not in self.cache:
            mid = (day + 0.5) * 21600
            self.cache[day] = precession_nutation(mid)
        N, equinox = self.cache[day]
        since_utc = t - data.TT_MINUS_UTC[self.year]
        ut1 = since_utc + np.interp(51544.5 + since_utc / 86400, self.mjd, self.dut1)
        d = ut1 / 86400
        gmst = np.radians((280.46061837 + 360.98564736629 * d + 0.000387933 * (d / 36525) ** 2) % 360)
        return rz(gmst + equinox) @ N


class Gravity:
    """Spherical harmonics by the Cunningham recursion (Montenbruck & Gill, section 3.2)."""

    def __init__(self, degree):
        self.N = N = degree
        self.C, self.S = data.gravity(degree)
        n, m = np.arange(N + 2)[:, None], np.arange(N + 2)[None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            self.a = np.where(n > m, (2 * n - 1) / (n - m), 0.0)
            self.b = np.where(n > m, (n + m - 1) / (n - m), 0.0)
        n, m = n[:N + 1], m[:, :N + 1]
        self.f = np.where(n >= m, (n - m + 1) * (n - m + 2) / 2, 0.0)
        self.g = np.where(n >= m, n - m + 1.0, 0.0)

    def __call__(self, r):
        """Acceleration in the Earth-fixed frame; r has shape (3, K)."""
        N, C, S = self.N, self.C, self.S
        r2 = (r * r).sum(0)
        x, y, z = r * RE / r2
        q = RE * RE / r2
        V, W = np.zeros((N + 2, N + 2, r.shape[1])), np.zeros((N + 2, N + 2, r.shape[1]))
        V[0, 0] = RE / np.sqrt(r2)
        for n in range(1, N + 2):
            V[n, n] = (2 * n - 1) * (x * V[n - 1, n - 1] - y * W[n - 1, n - 1])
            W[n, n] = (2 * n - 1) * (x * W[n - 1, n - 1] + y * V[n - 1, n - 1])
            a, b = self.a[n, :n, None] * z, self.b[n, :n, None] * q
            V[n, :n] = a * V[n - 1, :n] - (b * V[n - 2, :n] if n > 1 else 0)
            W[n, :n] = a * W[n - 1, :n] - (b * W[n - 2, :n] if n > 1 else 0)
        up_v, up_w = V[1:, 1:], W[1:, 1:]                       # order m + 1
        dn_v, dn_w = V[1:, :N], W[1:, :N]                       # order m - 1, for m >= 1
        e = lambda A, B: np.einsum("nm,nmk->k", A, B)
        half, f = 0.5, self.f[:, 1:]
        ax = -e(C[:, :1], up_v[:, :1]) + half * (-e(C[:, 1:], up_v[:, 1:]) - e(S[:, 1:], up_w[:, 1:])) \
            + e(f * C[:, 1:], dn_v) + e(f * S[:, 1:], dn_w)
        ay = -e(C[:, :1], up_w[:, :1]) + half * (-e(C[:, 1:], up_w[:, 1:]) + e(S[:, 1:], up_v[:, 1:])) \
            - e(f * C[:, 1:], dn_w) + e(f * S[:, 1:], dn_v)
        az = -e(self.g * C, V[1:, :N + 1]) - e(self.g * S, W[1:, :N + 1])
        return MU / RE**2 * np.array([ax, ay, az])


def third_body(r, s, mu):
    d = s[:, None] - r
    return mu * (d / ((d * d).sum(0)) ** 1.5 - (s / (s @ s) ** 1.5)[:, None])


def density(r, sun):
    """Harris-Priester density in kg/m3.  The day-side bulge trails the Sun by 30 degrees."""
    R = np.sqrt((r * r).sum(0))
    h = R - 6378.137 * (1 - (r[2] / R) ** 2 / 298.257)
    lo, hi = (np.exp(np.interp(h, HP[:, 0], np.log(HP[:, k]))) for k in (1, 2))
    a = np.arctan2(sun[1], sun[0]) + np.radians(30)
    c = np.hypot(sun[0], sun[1])
    bulge = np.array([c * np.cos(a), c * np.sin(a), sun[2]]) / np.sqrt(sun @ sun)
    return lo + (hi - lo) * (0.5 + 0.5 * (bulge @ r) / R) ** 2          # cos^4(psi/2), between poles and equator


class Model:
    """Force model.  `drag` is Cd A / m in m2/kg when a state does not carry its own."""

    def __init__(self, degree=36, bodies=True, drag=True, year=2026, moon="moon_iss", sun="sun_iss"):
        self.gravity = Gravity(degree) if degree >= 2 else None
        self.bodies, self.drag = bodies, drag
        self.frame = Frame(year)
        self.moon, self.sun = data.curve(moon), data.curve(sun)

    def acceleration(self, t, r, v, b):
        if self.gravity:
            E = self.frame(t)
            a = E.T @ self.gravity(E @ r)
        else:
            a = -MU * r / (r * r).sum(0) ** 1.5
        if self.bodies or self.drag:
            sun = self.sun(t)
        if self.bodies:
            a = a + third_body(r, sun, MU_SUN) + third_body(r, self.moon(t), MU_MOON)
        if self.drag:
            w = v - OMEGA * np.array([-r[1], r[0], 0 * r[0]])
            a = a - 0.5 * density(r, sun) * b * np.sqrt((w * w).sum(0)) * w * 1e3      # km/s2 from kg/m3, m2/kg, km/s
        return a

    def propagate(self, t0, y0, times, tol=TOL):
        """States of shape (7, K): position, velocity and ballistic coefficient (0.01 m2/kg).
        Returns an array (len(times), 7, K).  Times may run forward or backward."""
        y0 = np.asarray(y0, float)
        flat = y0.ndim == 1
        y0 = y0.reshape(7, -1)
        K, b = y0.shape[1], y0[6] * 0.01

        def rhs(t, y):
            y = y.reshape(6, K)
            return np.concatenate([y[3:], self.acceleration(t, y[:3], y[3:], b)]).ravel()

        times = np.atleast_1d(np.asarray(times, float))
        out = np.empty((len(times), 7, K))
        out[:, 6] = y0[6]
        if len(times) == 1 and times[0] == t0:
            out[0] = y0
        else:
            atol = np.repeat([1e3, 1.0], 3 * K) * tol
            sol = solve_ivp(rhs, (t0, times[-1]), y0[:6].ravel(), "DOP853", times, rtol=tol, atol=atol, max_step=400)
            if not sol.success:
                raise RuntimeError(sol.message)
            out[:, :6] = sol.y.T.reshape(-1, 6, K)
        return out[:, :, 0] if flat else out

    STEP = np.array([0.01] * 3 + [1e-5] * 3 + [0.05])

    def with_partials(self, t0, y0, times, tol=TOL):
        """Trajectory and d(state)/d(initial state), by central differences over one joint integration."""
        P = np.concatenate([y0[:, None], y0[:, None] + np.diag(self.STEP), y0[:, None] - np.diag(self.STEP)], axis=1)
        out = self.propagate(t0, P, times, tol)
        return out[:, :, 0], (out[:, :, 1:8] - out[:, :, 8:15]) / (2 * self.STEP)
