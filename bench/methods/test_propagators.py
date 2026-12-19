# SPDX-License-Identifier: MIT
"""Fast regression tests for the matrix-free propagators (about 10 s)."""
import sys
import unittest
from unittest.mock import patch
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "numerics"))
from propagators import (TABLE3, SpinModes, chain_parameters, evolve_exact,  # noqa: E402
                         evolve_spectators, evolve_typical, thermal_weights)
from clos_ed import evolve as dense  # noqa: E402
from chain import modes  # noqa: E402


class Propagators(unittest.TestCase):
    def setUp(self):
        w1, Om, nb = TABLE3[2]
        self.P = chain_parameters(2, w1, Om, nb)
        self.times = np.linspace(0, 4 / Om, 21)
        self.ref, _ = dense(2, 6, self.P["omega"], 0.54, Om, 0.0, nb, self.times, weights=modes(2)[1])

    def test_negative_detuning(self):
        from scipy.linalg import expm
        model = SpinModes([.7], [.54], .73, [2], wz=-2.5)
        x = np.zeros((2, 3, 1), complex)
        x[0, 0, 0] = 1.
        h = model.apply(np.eye(6, dtype=complex).reshape(2, 3, 6)).reshape(6, 6)
        ref = expm(-2j*np.pi*h*.2) @ x.ravel()
        np.testing.assert_allclose(model.step(x, .2).ravel(), ref, atol=1e-11, rtol=0)

    def test_spectator_se_clusters_by_draw(self):
        rows = [np.array([[v, v]]) for v in (-.6, .3, .9)]
        with patch("propagators._typical_with_weights", side_effect=rows):
            mean, se = evolve_spectators(self.P, [3, 3], [1], [.25], R=2, S=3)
        self.assertAlmostEqual(mean[0], .2)
        self.assertAlmostEqual(se[0], np.std([-.6, .3, .9], ddof=1)/np.sqrt(3))
        with self.assertRaises(ValueError):
            evolve_spectators(self.P, [3, 3], [1], [.25], R=2, S=1)

    def test_exact_ensemble_matches_dense(self):
        m = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [6, 6])
        z, kept, n = evolve_exact(m, self.P["nbar"], self.times, pcut=0)
        self.assertEqual(n, 49)
        self.assertLess(abs(z - self.ref).max(), 1e-10)

    def test_full_window_equals_cutoff(self):
        a = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [6, 6])
        b = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [np.arange(7), 6])
        X = np.random.default_rng(0).standard_normal((2, a.d, 3)) + 0j
        self.assertLess(abs(a.apply(X) - b.apply(X)).max(), 1e-13)

    def test_norm_and_typicality(self):
        m = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [6, 6])
        z, se = evolve_typical(m, self.P["nbar"], self.times, R=64, seed=3)
        self.assertLess(np.sqrt(np.mean((z - self.ref) ** 2)), 4 * se.mean())
        self.assertAlmostEqual(thermal_weights(self.P["nbar"], m.q).sum(), 1.0, places=12)

    def test_common_random_numbers(self):
        """Shared Fock states draw identical phases across cutoffs."""
        a = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [6, 6])
        b = SpinModes(self.P["omega"], self.P["eta"], self.P["Om"], [8, 8])
        za = evolve_typical(a, self.P["nbar"], self.times[:2], R=4, seed=5, grid=[30, 30], return_samples=True)
        zb = evolve_typical(b, self.P["nbar"], self.times[:2], R=4, seed=5, grid=[30, 30], return_samples=True)
        self.assertLess(abs(za[0] - zb[0]).max(), 1e-12)  # t = 0: both are +1 per sample


if __name__ == "__main__":
    unittest.main()
