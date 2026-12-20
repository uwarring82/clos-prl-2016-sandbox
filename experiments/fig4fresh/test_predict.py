# SPDX-License-Identifier: MIT
"""Tests of frozen training, controls and the per-count veto."""
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import predict as p


class TestModel(unittest.TestCase):
    def test_decision(self):
        def case(m, c, base=1., veto=False):
            r = dict(mean=base, mixed_within=m, component_within=c)
            return p.verdict({"both": r, "2": r, "3": dict(r, mixed_within=c) if veto else r})
        self.assertEqual(case(.95, 1), "mixed")
        self.assertEqual(case(.951, 1), "inconclusive")
        self.assertEqual(case(1, .9), "component")
        self.assertEqual(case(.7, 1, .6), "inconclusive")
        self.assertEqual(case(.7, 1, veto=True), "inconclusive")

    def test_known_power(self):
        rows = [dict(n=n, det=d, sd={"inf": n/d**.7}, mixed={"inf": d},
                     component={"inf": 1/d}) for n in (2, 3) for d in (1, 2, 3)]
        m = p.models(rows, "inf")
        self.assertAlmostEqual(m["mixed_within"]["p"], .7)
        self.assertAlmostEqual(m["component_within"]["p"], -.7)
        r = p.predict(m, 2, 1.5, {"mixed": 1.5, "component": 1/1.5})
        self.assertAlmostEqual(r["mixed_within"], math.log(2/1.5**.7))
        self.assertAlmostEqual(r["interpolate"], math.log(2)*.65)

    def test_archive(self):
        self.assertEqual(len(set(p.GRID)), 20)
        m = p.models(p.training(), "inf")
        self.assertAlmostEqual(m["mixed_within"]["p"], .9587835342)
        self.assertAlmostEqual(m["component_within"]["p"], .1575937435)


if __name__ == "__main__":
    unittest.main()
