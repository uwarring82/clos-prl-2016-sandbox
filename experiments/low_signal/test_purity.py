# SPDX-License-Identifier: MIT
"""Deterministic arithmetic checks only. These rows are artificial."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from purity import score


class PurityChecks(unittest.TestCase):
    def setUp(self):
        self.ref = {k: (0.25, 0.0025) for k in ("continuous", "20", "40")}
        self.rows = np.tile([0.2, 0.3], (20, 32))
        self.rows[-1] = 0.26

    def test_primary(self):
        other = self.rows.copy()
        other[:, 16:] = 0.5
        out = score(other, other, other, other, self.ref, 0.5)
        self.assertTrue(out["passed"])
        json.dumps(out, allow_nan=False)
        self.assertEqual(set(out["results"]["X20"]), {"8", "16", "32", "64"})
        self.assertNotIn("normal", out["results"]["X20"]["16"])
        row = out["results"]["Y40"]["16"]
        self.assertEqual(row["student"]["grid"]["hits"], 19)
        self.assertEqual(row["normal"]["grid"]["hits"], 20)
        self.assertAlmostEqual(row["exact_cv"], 0.2)
        np.testing.assert_allclose(row["student"]["grid"]["wilson95"], [0.7638688, 0.9911186], atol=1e-6)
        self.assertAlmostEqual(row["inverse_mean"], (19 * 4 + 1 / 0.26) / 20)
        self.assertAlmostEqual(row["grid"]["gain_bias"], (1 / 0.26 - 4) / 40)
        self.assertAlmostEqual(row["continuous"]["rmse"], 0.01 / np.sqrt(20))

    def test_unbounded_and_reference_shift(self):
        rare = np.zeros((2, 16))
        rare[:, 0] = 4
        self.ref["continuous"] = (0.5, 0.0025)
        out = score(rare, rare, rare, rare, self.ref, 0.5)
        self.assertFalse(out["passed"])
        self.assertFalse(out["checks"]["quadrature"])
        self.assertFalse(out["checks"]["inverse_bias"])
        summary = out["results"]["Y40"]["16"]
        self.assertEqual(summary["student"]["unbounded_inverse_fraction"], 1)
        self.assertEqual(summary["student"]["continuous"]["hits"], 2)
        self.assertEqual(summary["normal"]["continuous"]["hits"], 0)
        self.assertEqual(summary["normal"]["grid"]["hits"], 2)

    def test_reject_invalid(self):
        for bad in (self.rows[:1], self.rows*0, -self.rows, self.rows*np.nan):
            with self.assertRaises(ValueError):
                score(bad, self.rows, self.rows, self.rows, self.ref, 0.5)


if __name__ == "__main__":
    unittest.main()
