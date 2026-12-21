# SPDX-License-Identifier: MIT
"""Deterministic four-level checks, including sampled aliases and near degeneracy."""
from itertools import product
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import simpson

sys.path.insert(0, str(Path(__file__).resolve().parent))
from operators import operators, apply, moments


class OperatorTests(unittest.TestCase):
    def test_block_edges(self):
        # The last diagonal entry and the first nonzero energy row lie in later blocks.
        w = np.linspace(.001, .003, 257)
        up = np.eye(257, 514, k=257)
        for k in operators(np.zeros(514), up, w, 1.).values():
            np.testing.assert_allclose(k, np.diag(w**2), rtol=2e-15, atol=0)
            k[0, -1], k[-1, 0] = 1j, -1j
            np.testing.assert_allclose(moments(k), [w @ w, 2.], atol=1e-15, rtol=0)

    def test_quadrature(self):
        drive = 1.25
        up = np.array([[1, 1, 1, 1], [1, -1, 1, -1]]) / 2
        w = np.array([0.49, 0.35])
        phases = np.array(list(product([1, 1j, -1, -1j], repeat=2))).T
        for cycles in ([0., 0.167, 0.92, 3.21], [0., 1e-10, 120., 480. + 1e-6]):
            e = np.array(cycles) * drive / 12

            def direct(t):
                phase = np.exp(-2j * np.pi * np.outer(t * 12 / drive, e))
                a = (up * np.sqrt(w)[:, None]) * phase[:, None, :]
                h = a @ (up.T * np.sqrt(w))
                return (h.conj().transpose(0, 2, 1) @ h) * (2*(1-t))[:, None, None]

            for key, K in operators(e, up, w, drive).items():
                with self.subTest(cycles=cycles, key=key):
                    if key == "continuous":
                        # Independent Gauss-Legendre integration on 480 panels.
                        x, b = np.polynomial.legendre.leggauss(12)
                        t = ((np.arange(480)[:, None] + (x+1)/2) / 480).ravel()
                        ref = np.einsum("i,ijk->jk", np.tile(b, 480) / 960, direct(t))
                    else:
                        t = np.linspace(0., 1., 12 * int(key) + 1)
                        ref = simpson(direct(t), x=t, axis=0)
                    np.testing.assert_allclose(K, ref, rtol=0, atol=1e-13)
                    draws = apply(K, phases)
                    np.testing.assert_allclose(moments(K), [draws.mean(), draws.var()], atol=1e-15, rtol=0)
                    np.testing.assert_allclose(draws, (phases.conj().T @ ref @ phases).diagonal(),
                                               rtol=0, atol=3e-13)


if __name__ == "__main__":
    unittest.main()
