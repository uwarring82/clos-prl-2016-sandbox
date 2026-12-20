# SPDX-License-Identifier: MIT
"""Synthetic checks of mixed-state overlaps and their support bounds."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mixed  # noqa: E402


class MixedTests(unittest.TestCase):
    def test_synthetic_two_mode(self):
        box = mixed.compare([0.51, 0.79], [0.8, 0.6], 0.31, 0.98, 0.17,
                            [0.7, 0.4], 2, (1, 2), periods=2)
        self.assertLess(box["max_column_norm2_drift"], 1e-10)
        m1, m2 = 0.7, 0.4
        expected = (1 + m1 / (1 + m1) + m2 / (1 + m2)) / ((1 + m1) * (1 + m2))
        self.assertAlmostEqual(box["cores"][0]["ed"]["mass"], expected)
        for row, count in zip(box["cores"], (3, 6)):
            self.assertTrue(row["passed"])
            self.assertEqual(row["ed"]["components"], count)
            self.assertAlmostEqual(row["R_matrix_free"][0], row["ed"]["p2"])
            self.assertAlmostEqual(row["R_ed"][0], row["ed"]["p2"])
            self.assertLess(row["Q_self_only"], row["Q_fine"] - 1e-4)
            self.assertLess(row["fine_relative_error"], row["coarse_relative_error"])
            lo, hi = row["box_completion"]["D_normalised"]
            self.assertLess(lo, box["native_ed"]["D_normalised"])
            self.assertGreater(hi, box["native_ed"]["D_normalised"])
            tail = row["thermal_completion_fixed_H"]["omitted_p2"]
            self.assertAlmostEqual(tail + row["ed"]["p2"], 1 / ((1 + 2*m1) * (1 + 2*m2)))

    def test_no_displacement(self):
        # Spin Rabi oscillations with no mode transitions over one full period.
        box = mixed.compare([0.76], [1.0], 0., 0.8, 0., [0.9], 2, (2,), periods=1)
        row = box["cores"][0]
        expected = row["ed"]["p2"] * np.cos(np.pi * np.arange(41) / 40)**2
        np.testing.assert_allclose(row["R_matrix_free"], expected, atol=1e-12)
        self.assertAlmostEqual(row["ed"]["Q_raw"], row["ed"]["p2"] / 2)
        self.assertAlmostEqual(row["Q_self_only"], row["Q_fine"])
        self.assertAlmostEqual(row["box_completion"]["omitted_p2"], 0.)


if __name__ == "__main__":
    unittest.main()
