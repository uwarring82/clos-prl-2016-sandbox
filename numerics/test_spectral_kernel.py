# SPDX-License-Identifier: MIT
"""Synthetic checks of finite, centered spectral sums against sampled lines."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from spectral import components, kernel


class SpectralKernelChecks(unittest.TestCase):
    def test_geometric_sum_and_alias_limits(self):
        for r, length in [(7, 3), (8, 2)]:
            f = np.array([-3*r, -r-.13, -r/2, -.21, 0, .21, r/2, r-1e-9, r, 2*r])
            samples = np.exp(2j*np.pi*np.outer(np.arange(r*length)/r, f))
            np.testing.assert_allclose(kernel(f, r, length), samples.mean(axis=0),
                                       atol=1e-13, rtol=0)
            np.testing.assert_allclose(kernel(-r, r, length), 1, atol=1e-14, rtol=0)

    def check_lines(self, frequencies, coefficients):
        # Fractional starts distinguish physical phases of sampling aliases.
        f, c = np.array(frequencies), np.array(coefficients, dtype=complex)
        starts = np.array([0., .03125, 1.17, 7.])
        r, length = 8, 3
        n = r*length
        actual = components(f, c, starts, r, length)
        self.assertEqual(actual.shape, (len(starts), 3))
        for x, row in zip(starts, actual, strict=True):
            t = x+np.arange(n)/r
            lines = c*np.exp(2j*np.pi*np.outer(t, f))
            z = 2.75+2*lines.sum(axis=1).real
            centered = lines-lines.mean(axis=0)
            gram = centered.conj().T @ centered
            diagonal = 2*np.trace(gram).real
            beats = 4*np.triu(gram, 1).real.sum()
            sums = 2*(centered.sum(axis=1)**2).real.sum()
            expected = np.array([diagonal, beats, sums])/(n-1)
            np.testing.assert_allclose(row, expected, atol=1e-12, rtol=0)
            np.testing.assert_allclose(row.sum(), z.var(ddof=1), atol=1e-12, rtol=0)

    def test_self_harmonic_and_nonzero_window_mean(self):
        self.check_lines([.093], [.2-.3j])

    def test_coherent_cancellation_and_nearby_gaps(self):
        self.check_lines([.61, .61], [.15+.4j, -.15-.4j])
        self.check_lines([.61, .61+1e-8, .73], [.15+.4j, -.22j, .37])

    def test_sampled_constants_and_aliased_sums_and_differences(self):
        self.check_lines([8., 16.], [.25j, -.12+.3j])
        self.check_lines([.3, 7.7, 8.3, 4.], [.21j, .32-.07j, -.13, .15+.23j])
