# SPDX-License-Identifier: MIT
"""Synthetic tests of the supplements. No Table III evolutions."""

from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import supplement as sup
from reference import stationary
from run import ed


class Supplement(unittest.TestCase):
    def test_local_sd_matches_frozen_trace_kernel(self):
        rng = np.random.default_rng(3)
        e = np.sort(rng.normal(size=12))
        c = rng.normal(size=(12, 12))
        c = 0.5 * (c + c.T)
        starts = np.array([1.0, 9.0, 4321.5])
        t = (starts[:, None] + np.arange(81) / 20) / 1.3
        want = ed._spin_trace(e, c, t.ravel()).reshape(3, 81).std(axis=1, ddof=1)
        np.testing.assert_allclose(sup.local_sd(e, c, 1.3, starts), want, rtol=1e-9)

    def test_mean_square_matches_frozen_reference(self):
        """Uniform starts over one common period reproduce the frozen stationary variance."""
        e = np.array([0.0, 0.125, 0.5])
        c = np.array([[0.2, 0.17, 0.03], [0.17, -0.1, 0.11], [0.03, 0.11, 0.05]])
        sd = sup.local_sd(e, c, 1.0, 1000 + np.arange(1024) * 8 / 1024)
        gaps, amps = np.array([0.125, 0.375, 0.5]), np.array([0.17, 0.11, 0.03])
        self.assertAlmostEqual(np.mean(sd**2), stationary(gaps, amps, 1.0, 20), places=12)
        self.assertGreater(sd.max() / sd.min(), 1.05)

    def test_chance_needs_an_elevated_start(self):
        flat = dict(n=1, kHz=0, rms=1.0, first=[1.0] * 50, second=[0.5] * 50)
        high = dict(n=2, kHz=0, rms=1.0, first=[2.0] * 50, second=[1.0] * 50)
        out = sup.chance([flat, high])
        self.assertEqual((out["n1_0"]["rules2_3"], out["n1_0"]["rules1_3"]), (1.0, 0.0))
        self.assertEqual(out["n2_0"]["rules1_3"], 1.0)


if __name__ == "__main__":
    unittest.main()
