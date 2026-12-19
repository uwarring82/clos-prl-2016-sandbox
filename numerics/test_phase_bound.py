# SPDX-License-Identifier: MIT
"""Analytic checks for continuous-start bounds at fixed sample cadence."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from phase_bound import bracket, check, derivatives
import spectral as sp


class PhaseBoundChecks(unittest.TestCase):
    def test_linear_crossing_and_strict_threshold(self):
        x = np.arange(4, dtype=float)
        line = lambda u: .5-u
        out = bracket(x, line(x), 0., 0., 0., 0, line)
        self.assertEqual(out['detected_crossings'], 1)
        self.assertEqual(out['unresolved_cells'], 0)
        self.assertAlmostEqual(out['fraction_lower'], 1/6)
        self.assertAlmostEqual(out['fraction_upper'], 1/6)
        flat = bracket(x, np.ones_like(x), 1., 0., 0., 0, np.ones_like)
        self.assertEqual(flat['fraction_upper'], 0)
        self.assertEqual(flat['detected_runs'], 0)

    def test_hidden_excursion_and_unresolved_cell(self):
        x = np.array([0., 1.])
        # Exact curvature magnitude 2. Positive between .3 and .7.
        peak = lambda u: .04-(u-.5)**2
        coarse = bracket(x, peak(x), 0., 2., 1e-8, 0, peak)
        self.assertEqual(coarse['unresolved_cells'], 1)
        self.assertEqual(coarse['unresolved_intervals'], [[0., 1.]])
        self.assertEqual(coarse['unresolved_width'], 1.)
        self.assertLessEqual(coarse['fraction_lower'], .4)
        self.assertGreaterEqual(coarse['fraction_upper'], .4)
        fine = bracket(x, peak(x), 0., 2., 1e-8, 8, peak)
        self.assertEqual(fine['extra_runs'], 1)
        self.assertEqual(fine['unresolved_cells'], 0)
        self.assertEqual(fine['detected_crossings'], 2)
        self.assertLessEqual(fine['fraction_lower'], .4)
        self.assertGreaterEqual(fine['fraction_upper'], .4)
        self.assertGreaterEqual(fine['max_upper'], .04)

    def test_guard_does_not_discard_ambiguous_endpoint(self):
        x = np.array([0., 1.])
        line = lambda u: 1e-9-u
        out = bracket(x, line(x), 0., 0., 1e-8, 3, line)
        self.assertEqual(out['unresolved_cells'], 1)
        self.assertEqual(out['unresolved_width'], 1/8)
        self.assertEqual(out['fraction_lower'], 0.)
        self.assertGreaterEqual(out['fraction_upper'], 1e-9)

    def test_physical_frequency_and_dropped_partner(self):
        # The second line aliases the first in the samples inside a window,
        # but their relative phase depends on the continuously varying start.
        f = np.array([.5, 8.5])
        c = np.array([.2, .0001j])
        pairs = np.array([[0, 1], [1, 2]])
        full = sp.Spectrum(f, c, pairs, 0., 2)
        short = sp.Spectrum(f[:1], c[:1], pairs[:1], 2*abs(c[1]), 2)
        x = np.arange(129)/128
        sd = np.sqrt(sp.components(f, c, x, 8, 2).sum(axis=1))
        # Over exactly one cycle the sum harmonics vanish.
        factor = 4*16/15*abs(c[0]*c[1])
        for spectrum in (full, short):
            bounds = derivatives(spectrum, 8.5, 8, 2, sd.min(), 1/128, 1e-8)
            for name, k in [('variance_first', 1), ('variance_second', 2)]:
                self.assertGreaterEqual(bounds[name]+1e-12, factor*(2*np.pi*8)**k)
        cfg = dict(start_divisions=[128], reference=3, first_start=1, band=.001,
                   numeric_guard=1e-8, max_halvings=8)
        out = check(cfg, [(full, 8.5)]*2, 8, 2, np.array([sd, sd]))
        self.assertEqual(out['fraction_upper'], 0)
        with self.assertRaises(ValueError):
            check(cfg, [(short, 8.5)]*2, 8, 2, np.array([sd, sd]))
        with self.assertRaises(ValueError):
            derivatives(full, 8.5, 8, 2, 0., 1/128, 1e-8)
