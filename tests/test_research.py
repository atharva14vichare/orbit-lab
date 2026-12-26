"""Checks of the research code.  Skipped when numpy, scipy or the downloaded data are missing."""
import unittest
from pathlib import Path

try:
    import numpy as np
    from scipy.special import lpmv
    from research import data, dynamics, mission, tracking
    READY = (Path(data.DATA) / "sun_iss.txt").exists()
except ImportError:
    READY = False


@unittest.skipUnless(READY, "needs numpy, scipy and the data (python -m research.fetch_data)")
class Research(unittest.TestCase):
    def test_gravity_is_the_slope_of_the_potential(self):
        C, S = data.gravity(20)

        def potential(p):
            R = np.linalg.norm(p); lon = np.arctan2(p[1], p[0]); u = 0
            for n in range(21):
                for m in range(n + 1):
                    u += (dynamics.RE / R) ** n * (-1) ** m * lpmv(m, n, p[2] / R) * (C[n, m] * np.cos(m * lon) + S[n, m] * np.sin(m * lon))
            return dynamics.MU / R * u
        x = np.array([4000.0, 3000, 4500])
        slope = [(potential(x + e) - potential(x - e)) / 0.2 for e in np.eye(3) * 0.1]
        np.testing.assert_allclose(dynamics.Gravity(20)(x[:, None])[:, 0], slope, atol=1e-11)

    def test_frame_is_a_rotation(self):
        E = dynamics.Frame()(data.station_ephemeris()[0][0])
        np.testing.assert_allclose(E @ E.T, np.eye(3), atol=1e-12)

    def test_first_hour_of_the_space_station(self):
        t, r, v = data.station_ephemeris()
        out = dynamics.Model(degree=36).propagate(t[0], np.r_[r[0], v[0], 0.3546], t[:16])
        self.assertLess(np.linalg.norm(out[-1, :3] - r[15]), 0.005)

    def test_integrator_error_is_small(self):
        t, r, v = data.station_ephemeris()
        model, x = dynamics.Model(degree=36), np.r_[r[0], v[0], 0.35]
        day = [t[0] + 86400]
        miss = model.propagate(t[0], x, day)[0, :3] - model.propagate(t[0], x, day, 1e-13)[0, :3]
        self.assertLess(np.linalg.norm(miss), 2e-4)                             # 20 cm after a day

    def test_partials_match_a_real_change(self):
        t, r, v = data.station_ephemeris()
        model, x = dynamics.Model(degree=8), np.r_[r[0], v[0], 0.35]
        path, phi = model.with_partials(t[0], x, [t[20]])
        d = np.array([0.02, -0.01, 0.03, 1e-5, 2e-5, -1e-5, 0.02])
        moved = model.propagate(t[0], x + d, [t[20]])
        np.testing.assert_allclose(moved[0, :3] - path[0, :3], (phi[0] @ d)[:3], atol=1e-5)

    def test_lambert_arrives(self):
        r1, r2, tof = np.array([[1.47e8, 1e7, 1e6]]), np.array([[-1.9e8, 1.1e8, 5e6]]), np.array([2.5e7])
        v1, v2 = mission.lambert(r1, r2, tof)
        sun_only = lambda t, r, v: -dynamics.MU_SUN * r / np.linalg.norm(r) ** 3
        end = mission.coast(sun_only, 0, r1[0], v1[0], [tof[0]])[0]
        self.assertLess(np.linalg.norm(end[:3] - r2[0]), 10)
        np.testing.assert_allclose(end[3:], v2[0], atol=1e-6)

    def test_scan_finds_the_june_correction(self):
        t, r, v = data.horizons("mom_sun")
        i = int(np.searchsorted(t, data.tt(data.dt.datetime(2014, 6, 11, 6)))) - 1
        force = mission.Cruise()
        jump = [np.linalg.norm(mission.coast(force, t[k], r[k], v[k], [t[k + 1]])[0][3:] - v[k + 1]) * 1e3 for k in range(i - 3, i + 5)]
        self.assertAlmostEqual(max(jump), 1.589, delta=0.02)
        self.assertLess(sorted(jump)[-2], 0.01)

    def test_range_derivatives(self):
        E, place = np.eye(3), tracking.station_vectors()[0][0]
        x = np.array([3000.0, 5500, 2600, -5, 3, 4.5, 0])
        z, H = tracking.observe(x, E, place)
        for k in range(6):
            h = np.zeros(7); h[k] = 1e-3
            num = (tracking.observe(x + h, E, place)[0] - tracking.observe(x - h, E, place)[0]) / 2e-3
            np.testing.assert_allclose(H[:, k], num, atol=1e-7)


if __name__ == "__main__":
    unittest.main()
