# SPDX-License-Identifier: MIT
"""Deterministic arithmetic fixtures for the 12-period overlap scorer."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from overlap import FIVE, integrals, label, summarize

FULL = 1/FIVE["B_full"]


class OverlapTests(unittest.TestCase):
    def test_simpson_and_nested_grid(self):
        u = np.arange(481)/480
        samples = np.stack([np.ones_like(u), 1-u, (1-u)**2])
        for q in integrals(samples):
            np.testing.assert_allclose(q, [1, 2/3, .5], atol=2e-15, rtol=0)
        alias = np.tile(FULL * (np.arange(481) % 2 == 0), (16, 1))
        score = summarize(alias, 1., FULL)
        self.assertAlmostEqual(score["Q20"], FULL)
        self.assertAlmostEqual(score["quadrature_relative"], 2.)
        self.assertTrue(score["quadrature_flag"])

    def test_frozen_centre(self):
        ref = FIVE["12"]
        rows = np.full((64, 481), FULL / ref["G_centre"])
        s = summarize(rows, 1., FULL)
        self.assertAlmostEqual(s["conditional_sd"], ref["sd_at_centre"])
        self.assertAlmostEqual(s["D"]["estimate"], ref["D_centre"])
        self.assertEqual((s["D_label"], s["G_label"]), ("inside", "inside"))
        self.assertAlmostEqual(s["support"]["G"]["lo"], s["G"]["lo"])
        self.assertFalse(s["quadrature_flag"])
        self.assertFalse(s["infinite_ceiling_conflict"])

    def test_raw_support_and_inverse(self):
        rows = np.repeat(np.array([1/498, 1/502]*8)[:, None], 481, axis=1)
        p = .99 * FULL
        s = summarize(rows, .98, p)
        self.assertAlmostEqual(s["D"]["estimate"], 1/rows[:, 0].mean())
        self.assertAlmostEqual(s["Q_se"], rows[:, 0].std(ddof=1)/4)
        self.assertAlmostEqual(s["G"]["hi"], p/s["Q"]["lo"])
        self.assertAlmostEqual(s["D"]["lo"], 1/s["Q"]["hi"])
        self.assertLess(s["support"]["D"]["lo"], s["D"]["lo"])
        self.assertAlmostEqual(s["support"]["G"]["hi"], FULL/s["Q"]["lo"])
        self.assertAlmostEqual(s["support"]["Q"]["hi"], (s["Q"]["hi"]**.5 + (FULL-p)**.5)**2)
        self.assertTrue(summarize(np.full_like(rows, 1/601), 1., FULL)["infinite_ceiling_conflict"])

    def test_unbounded_and_labels(self):
        rows = np.zeros((16, 481))
        rows[0] = FULL
        s = summarize(rows, 1., FULL)
        self.assertLess(s["Q"]["lo"], 0.)
        self.assertIsNone(s["D"]["hi"])
        self.assertIsNone(s["support"]["G"]["hi"])
        json.dumps(s, allow_nan=False)
        for lo, hi, verdict in [(1, 2, "inside"), (0, 1, "unresolved"), (2, 3, "unresolved"),
                                (1, None, "unresolved"), (3, None, "outside"), (0, .9, "outside")]:
            self.assertEqual(label(dict(lo=lo, hi=hi), (1, 2)), verdict)

    def test_invalid_inputs(self):
        for x in (np.ones((8, 481)), np.ones((16, 241)), np.zeros((16, 481)),
                  np.full((16, 481), np.nan), np.full((16, 481), -.1)):
            with self.assertRaises(ValueError):
                summarize(x, 1., FULL)


if __name__ == "__main__":
    unittest.main()
