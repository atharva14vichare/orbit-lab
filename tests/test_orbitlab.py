"""Checks against textbook results.  Run with:  python3 -m unittest"""
import math
import unittest

from orbitlab import launch, scenes, server
from orbitlab.physics import MU, OMEGA, RE, circular_speed, dot, elements, escape_speed, norm, period, propagate, state


class Physics(unittest.TestCase):
    def test_known_speeds(self):
        self.assertAlmostEqual(circular_speed(0), 7.905, 2)
        self.assertAlmostEqual(escape_speed(0), 11.18, 2)
        self.assertAlmostEqual(period(RE + 35786) / 3600, 23.934, 2)            # one sidereal day

    def test_orbit_closes_and_keeps_energy(self):
        r, v = state(300, 20000, 50, 10, 40)
        rows, end = propagate(r, v, period(RE + 10150))
        last = rows[-1]
        self.assertEqual(end, "time")
        self.assertLess(max(abs(a - b) for a, b in zip(last[1:4], r)), 1.0)     # km
        E = lambda q: dot(q[4:7], q[4:7]) / 2 - MU / norm(q[1:4])
        self.assertLess(max(abs(E(q) / E(rows[0]) - 1) for q in rows), 1e-6)

    def test_elements_round_trip(self):
        e = elements(*state(500, 9000, 63.4, 80, 270))
        for key, want in (("perigee", 500), ("apogee", 9000), ("inclination", 63.4)):
            self.assertAlmostEqual(e[key], want, 5)


class Experiments(unittest.TestCase):
    def test_cannon(self):
        self.assertEqual(scenes.cannon(200, 5)["kind"], "falls")
        self.assertEqual(scenes.cannon(200, circular_speed(200))["kind"], "circle")
        self.assertEqual(scenes.cannon(200, 9)["kind"], "ellipse")
        self.assertEqual(scenes.cannon(200, 11.1)["kind"], "escapes")
        self.assertEqual(scenes.cannon(200, 0)["end"], "impact")

    def test_hohmann_to_geostationary(self):
        h = scenes.hohmann(300, 35786)
        self.assertAlmostEqual(h["dv1"], 2426, delta=3)                         # textbook values, m/s
        self.assertAlmostEqual(h["dv2"], 1467, delta=3)
        self.assertAlmostEqual(h["hours"], 5.27, 1)
        self.assertAlmostEqual(norm(h["path"][-1][1:4]) - RE, 35786, delta=20)
        self.assertLess(scenes.hohmann(35786, 300)["dv1"], 0)                   # the way down brakes

    def test_burns(self):
        r, v = state(400, 400, 51.6)
        up = scenes.burn(r, v, prograde=100)["elements"]
        self.assertAlmostEqual(up["perigee"], 400, 3)
        self.assertGreater(up["apogee"], 700)
        turn = scenes.burn(r, v, normal=1000)["elements"]
        self.assertAlmostEqual(turn["inclination"], 51.6 + math.degrees(math.atan(1 / norm(v))), 2)

    def test_special_orbits(self):
        self.assertTrue(scenes.explore(505, 505, 97.4)["elements"]["sun_synchronous"])
        geo = scenes.explore(35786, 35786, 0)
        self.assertTrue(geo["elements"]["geostationary"])
        lons = [p[1] for p in geo["track"]]
        self.assertLess(max(lons) - min(lons), 1.0)                             # hangs over one place

    def test_low_orbits_decay_faster(self):
        T = [scenes.lifetime(h, 500, 4, years=30)["reentry"] for h in (250, 350, 450)]
        self.assertTrue(T[0] < T[1] < T[2])
        self.assertLess(scenes.lifetime(400, sun="active", years=30)["reentry"], scenes.lifetime(400, years=30)["reentry"])
        kept = scenes.lifetime(400, keep=True, fuel=120, years=5)
        self.assertIsNone(kept["reentry"])
        self.assertGreater(kept["boosts"], 0)


class Launch(unittest.TestCase):
    def test_rockets_reach_orbit(self):
        for args in (("LVM3", 8.0, 300.0, None, 20.0), ("LVM3", 4.0, 180.0, 35786.0, 20.0), ("PSLV", 1.0, 500.0, None, 97.4)):
            f = launch.launch(*args)
            self.assertTrue(f["ok"], args)
            self.assertAlmostEqual(f["elements"]["perigee"], args[2], delta=15)

    def test_too_heavy_or_too_short(self):
        self.assertFalse(launch.launch("LVM3", 16.0)["stable"])
        self.assertFalse(launch.launch("LVM3", 8.0, early=400)["stable"])
        self.assertEqual(launch.launch("LVM3", 8.0, kick=40)["after_end"], "impact")


class Server(unittest.TestCase):
    def test_inputs_are_checked(self):
        self.assertEqual(server.answer("cannon", {"altitude": ["200"], "speed": ["99"]})["elements"]["speed"], 15)
        for bad in ({"speed": ["nan"]}, {"speed": ["fast"]}):
            with self.assertRaises(ValueError):
                server.answer("cannon", bad)
        with self.assertRaises(ValueError):
            server.answer("launch", {"rocket": ["Saturn"]})


if __name__ == "__main__":
    unittest.main()
