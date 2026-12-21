# SPDX-License-Identifier: MIT
"""Deterministic tests on an artificial two-mode lattice. No study phases."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import propagate as p


class ToyPropagation(unittest.TestCase):
    def setUp(self):
        self.params = dict(omega=[.41, .83], eta=[.21, .27], Om=.91)
        self.grid = np.array([[.0, .125], [.25, .75]])
        self.enterContext(patch.dict(p.CUTS, low=(1, 0), main=(1, 1), bridge=(1, 1)))
        self.enterContext(patch.dict(p.TABLE3, {5: (.41, .91, [.25, 1.])}))
        self.enterContext(patch.object(p, "chain_parameters", return_value=self.params))
        self.seed = self.enterContext(patch.object(np.random, "PCG64"))
        rng = self.enterContext(patch.object(np.random, "Generator"))
        self.uniform = rng.return_value.random
        self.uniform.return_value = self.grid

    def test_paired_occupations(self):
        low = p._phases(123, "low", 6)
        self.seed.assert_called_once_with([20261221, 5, 123, 6, 49])
        self.uniform.assert_called_once_with((2, 2))
        np.testing.assert_array_equal(low, p._phases(123, "main", 6)[[0, 2]])
        np.testing.assert_array_equal(low, p._phases(123, "bridge", 6)[[0, 2]])
        np.testing.assert_allclose(p.weights("low"), [.4, .08])
        np.testing.assert_allclose(p.weights("main"), [.4, .2, .08, .04])
        np.testing.assert_allclose(p.weights("bridge"), [.4, 0., .08, 0.])

    def test_dense_trajectory(self):
        # Independent dense spectral reconstruction on all 981 spin and 481 lag nodes.
        for box in ("low", "bridge", "main"):
            with self.subTest(box=box):
                result = p.propagate(123, box, 6)
                m = p.RealFactors(**self.params, cutoffs=p.CUTS[box], wz=.123)
                drive = m.Om / 2 * np.kron(*m.D)
                h = np.block([[np.diag(m.E0 + .123/2), drive],
                              [drive.T, np.diag(m.E0 - .123/2)]])
                e, v = np.linalg.eigh(h)
                w = p.weights(box)
                phase = np.exp(2j*np.pi*self.grid[:, :m.q[1]].ravel())
                a = v[:m.d].T @ (np.sqrt(w)*phase)
                t = np.r_[np.arange(481)/40, 12 + np.arange(1, 741)/20]
                wave = np.exp(-2j*np.pi * np.outer(t/m.Om, e)) * a
                pop = np.abs(wave @ v.T)**2
                z = pop[:, :m.d].sum(1) - pop[:, m.d:].sum(1)
                np.testing.assert_allclose(result["spin"], np.r_[z[:481:2], z[481:]], atol=2e-11, rtol=0)
                np.testing.assert_allclose(result["overlap"], pop[:481, :m.d] @ w, atol=2e-11, rtol=0)
                self.assertAlmostEqual(result["mass"], w.sum())
                self.assertAlmostEqual(result["initial"], w @ w)
                self.assertGreater(result["matvecs"], 0)
                self.assertLess(result["norm_drift"], 1e-10)

    def test_bad_norm(self):
        for factor in (.9, float("nan")):
            with patch.object(p.RealFactors, "step", side_effect=lambda state, *a, **k: factor*state):
                with self.assertRaises(ArithmeticError):
                    p.propagate(123, "main", 6)


if __name__ == "__main__":
    unittest.main()
