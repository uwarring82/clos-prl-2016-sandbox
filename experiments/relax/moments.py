# SPDX-License-Identifier: MIT
"""Exact toy checks for forward mixed overlap and temporal spin variance.

Angular energies and time are dimensionless. The two up states have unequal
raw weights. Enumerating all fourth roots of unity independently per state
reproduces the uniform-phase moments used here (powers 0, ±1 and ±2).
"""

from itertools import product
import unittest

import numpy as np


def forward(x):
    """Integral of 2(1-u) exp(i x u) over 0 <= u <= 1."""
    # The real part is sinc squared. Use the series for small imaginary parts.
    x = np.asarray(x, dtype=float)
    small = np.abs(x) < 1e-3
    imag = np.divide(2 * (x - np.sin(x)), x * x, out=np.zeros_like(x), where=~small)
    return np.sinc(x / (2 * np.pi)) ** 2 + 1j * np.where(small, x / 3 - x**3 / 60, imag)


def cross_variance(traces):
    """Unbiased temporal sample variance of the ensemble spin for m iid rows."""
    m, length = traces.shape
    if min(m, length) < 2:
        raise ValueError("Need at least two draws and two time samples")
    c = traces - traces.mean(axis=1, keepdims=True)
    total = c.sum(axis=0)
    return (total @ total - np.sum(c * c)) / (m * (m - 1) * (length - 1))


class ToyMoments(unittest.TestCase):
    def setUp(self):
        # Four energy levels, two up states first. No ion model or study records.
        self.e = np.array([-1.2, 0.3, 1.8, 3.8])
        self.v = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]]) / 2
        self.w = np.array([0.53, 0.24])
        self.u = np.array(list(product([1, 1j, -1, -1j], repeat=2)))
        self.z = self.u * np.sqrt(self.w)

    def probabilities(self, time):
        evolution = (self.v * np.exp(-1j * self.e * time)) @ self.v.T
        return np.abs(self.z @ evolution[:, :2].T) ** 2

    def test_forward_variance(self):
        # Y(t)=sum_a w_a |(U(t)z)_a|². Integrate each draw before taking moments.
        nodes, weights = np.polynomial.legendre.leggauss(32)
        q = sum(
            weight * (1 - node) / 2 * (self.probabilities((node + 1) / 2)[:, :2] @ self.w)
            for node, weight in zip(nodes, weights, strict=True)
        )
        # Independently integrate in the energy basis. The window length is one.
        p = self.v[:2].T * np.sqrt(self.w)
        x = self.e[:, None] - self.e[None, :]
        k = p.T @ ((p @ p.T) * forward(x)) @ p
        draws = np.sum(self.u.conj() * (self.u @ k.T), axis=1)
        np.testing.assert_allclose(draws, q, atol=1e-14, rtol=0)
        self.assertAlmostEqual(q.mean(), k.trace().real)
        off = k - np.diag(k.diagonal())
        self.assertAlmostEqual(q.var(), np.sum(np.abs(off) ** 2))
        # Symmetrising lag preserves the mean but discards the imaginary part.
        sym = np.sum(self.u.conj() * (self.u @ k.real.T), axis=1).real
        self.assertAlmostEqual(sym.mean(), q.mean())
        self.assertAlmostEqual(q.var() - sym.var(), np.sum(off.imag**2))
        self.assertGreater(q.var(), sym.var() + 1e-6)

    def test_spin_window(self):
        traces = np.array([self.probabilities(t) @ [1, 1, -1, -1] for t in np.linspace(0.2, 1.2, 11)]).T
        exact = traces.mean(axis=0).var(ddof=1)
        # Ordered pairs with replacement represent independent phase draws.
        pairs = np.array(list(product(traces, repeat=2)))
        self.assertAlmostEqual(np.mean([cross_variance(pair) for pair in pairs]), exact)
        plug_in = pairs.mean(axis=1).var(axis=1, ddof=1)
        self.assertGreater(plug_in.mean(), exact + 1e-6)
        # Negative estimates are possible and must survive aggregation.
        self.assertAlmostEqual(cross_variance(np.array([[1.0, -1.0], [-1.0, 1.0]])), -2.0)


if __name__ == "__main__":
    unittest.main()
