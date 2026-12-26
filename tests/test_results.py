"""The numbers quoted in the README and the notes must match the saved results."""
import json
import math
import unittest
from pathlib import Path

RESULTS = Path(__file__).resolve().parent.parent / "results"


@unittest.skipUnless((RESULTS / "mission.json").exists() and (RESULTS / "tracking.json").exists(), "studies not run yet")
class Results(unittest.TestCase):
    def setUp(self):
        self.mission = json.loads((RESULTS / "mission.json").read_text())
        self.tracking = json.loads((RESULTS / "tracking.json").read_text())

    def test_burns_against_isro(self):
        main = [b for b in self.mission["burns"] if b["body"] != "Sun"]
        self.assertEqual(len(main), 8)
        for b in main:
            length, dv, _ = b["reported"]
            if length:
                self.assertLess(abs(b["length"] - length), 6)
            if dv:
                self.assertLess(abs(b["dv"] - dv), 0.5)
        self.assertEqual(main[7]["start_ist"], "2014-09-24 07:17:32")
        self.assertEqual(main[4]["start_ist"], "2013-11-12 05:03:50")

    def test_mars_arrival(self):
        page = RESULTS.parent / "orbitlab" / "web" / "data" / "research.json"
        mars = json.loads(page.read_text())["mars"]
        size = lambda p: sum(x * x for x in p) ** 0.5
        # Kepler's third law links the measured period to the orbit left by the burn
        axis = mars["radius"] + (mars["low"] + mars["high"]) / 2
        self.assertAlmostEqual(mars["period"] / (2 * math.pi * (axis**3 / mars["mu"]) ** 0.5), 1, delta=0.01)
        self.assertGreater(min(size(q[1:4]) for q in mars["path"]), mars["radius"] + 300)
        speed, r = size(mars["path"][-1][4:7]), size(mars["path"][-1][1:4])
        self.assertLess(speed**2 / 2, mars["mu"] / r)             # held by Mars
        self.assertGreater(size(mars["free"][-1]), 300000)        # without the burn it leaves

    def test_window(self):
        w = self.mission["window"]
        self.assertAlmostEqual(w["lambert_same_dates"]["total"] - w["best"]["total"], 7, delta=1)

    def test_error_bars(self):
        for arc in self.tracking["arcs"]:
            self.assertGreater(arc["batch"]["nees"], 200)
            self.assertLess(arc["chi2"], 1.15)
        scores = [r["filter"]["nees"] for r in self.tracking["rounds"]["random kicks"]]
        self.assertAlmostEqual(sum(scores) / len(scores), 12.0, delta=0.2)
