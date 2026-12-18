# SPDX-License-Identifier: MIT
"""Analytic controls for the retrospective three-beat enclosures."""
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from forecast import series, starts
from forecast_score import frozen
from reversal_bound import check, proxy_plus
from spectral import Spectrum


class ReversalBoundChecks(unittest.TestCase):
    def test_locked_terms_reproduce_integer_grid(self):
        cfg, cases = frozen()
        for case in cases:
            ref = case['reference_sd']
            for row in case['predictions']:
                length, terms = row['length'], row['terms']
                _, d = series(cfg, ref, length, terms)
                pp = proxy_plus(starts(cfg, length), ref, terms)
                np.testing.assert_allclose(pp-ref[0], d, rtol=0, atol=1e-14)
                if length in (60, 72):
                    amplitude = sum(np.hypot(*t['coefficient']) for t in terms)
                    self.assertLess(ref[1]**2+amplitude, ref[0]**2)

    def test_hidden_excursions_in_both_substitutions(self):
        # Frequencies alias on the internal clock, but their relative phase
        # changes with the window start. Both endpoints hide a central peak.
        cfg = dict(start_divisions=[1], reference=17, first_start=0, band=.001,
                   numeric_guard=1e-8, max_halvings=8)
        scale = np.sqrt(2*16/15)
        zero = Spectrum(np.array([1/16]), np.array([.295/scale]), np.array([[0, 1]]), 0., 1)
        plus = Spectrum(np.array([1/16, 17/16]), np.array([.2, -.01]), np.array([[0, 1], [1, 2]]), 0., 2)
        spectra = [(zero, 1/16), (plus, 17/16)]
        sd = np.array([[.295]*2, [.19*scale]*2])
        ref = [.3, .3]
        terms = [dict(frequency=-1., coefficient=[-.01, 0.])]
        out = check(cfg, spectra, 1, 16, sd, ref, terms)
        np.testing.assert_allclose(proxy_plus(np.array([0., .5]), ref, terms), np.sqrt([.08, .10]))
        self.assertAlmostEqual(out['proxy']['triangle_upper'], np.sqrt(.10)-.3)
        self.assertAlmostEqual(out['restore_zero']['triangle_upper'], np.sqrt(.10)-.295+1e-8)
        self.assertAlmostEqual(out['proxy']['variance_second'], .01*(2*np.pi)**2)
        for name, peak in [('proxy', np.sqrt(.10)-.3), ('restore_plus', .21*scale-.3),
                           ('restore_zero', np.sqrt(.10)-.295)]:
            result = out[name]
            self.assertEqual(result['extra_runs'], 1)
            self.assertEqual(result['detected_crossings'], 2)
            self.assertEqual(result['unresolved_cells'], 0)
            self.assertGreaterEqual(result['max_upper'], peak)
        with self.assertRaises(ValueError):
            check(cfg, spectra, 1, 16, sd[:, :-1], ref, terms)
        with self.assertRaises(ValueError):
            check(cfg, spectra, 1, 16, sd, [.3, .05], terms)
        with self.assertRaises(ValueError):
            proxy_plus(np.array([0.]), [.3, .05], terms)
