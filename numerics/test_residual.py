# SPDX-License-Identifier: MIT
"""Algebraic controls and regression checks for the retrospective residuals."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import residual as res
import residual_check as check
from residual_plot import contributions
from spectral import Spectrum

FOLDER = ROOT/'results/residual'
DATA = (FOLDER/'run.json').read_bytes()
RECORD = json.loads(DATA)
REPLAY = json.loads((FOLDER/'check.json').read_bytes())


class ResidualChecks(unittest.TestCase):
    def test_synthetic_nonzero_means(self):
        # Non-integer cycles, complex coefficients and deliberately shuffled labels.
        lines = Spectrum(np.array([.037, .017, .024, .061]),
                         np.array([.05j, .09-.021j, .033+.01j, -.052]),
                         np.array([[7, 8], [3, 4], [1, 2], [5, 6]]), 0., 4)
        rate, u = 8, 2.375
        t = u+np.arange(rate*60)/rate
        samples = 2*lines.c*np.exp(2j*np.pi*np.outer(t, lines.f))
        reference = .0123
        v, retained, raw, centered = check.groups(samples, [(1, 2), (1, 3), (2, 3)], reference)
        self.assertAlmostEqual(v, (samples.real.sum(axis=1)+.37).var(ddof=1))
        self.assertGreater(abs(raw['mean']), 1e-6)
        for kind in ('sum', 'difference'):
            i, j, f, a, b = res.products(lines, kind, rate, 60)
            for k, (l, r) in enumerate(zip(i, j, strict=True)):
                for remove_mean, coef in [(False, a), (True, b)]:
                    value = (coef[k]*np.exp(2j*np.pi*f[k]*u)).real
                    self.assertAlmostEqual(value, check.product(samples, l, r, kind, remove_mean))
        pairs = [[[1, 2], [3, 4]], [[1, 2], [5, 6]], [[3, 4], [5, 6]]]
        args = (lines, .73, rate, np.array([u]), reference)
        direct = np.array([[.035], [v]])
        row, = res.detuning(*args, [retained], pairs, direct, True, .001)
        for key, group in [('raw', raw), ('centered', centered)]:
            for name in group:
                self.assertAlmostEqual(group[name], row[key][name])
            self.assertAlmostEqual(row[key+'_error'], 0)
        with self.assertRaises(ValueError):
            res.detuning(*args, [retained+.001], pairs, direct, True, .001)
        with self.assertRaises(ValueError):
            res.detuning(*args, [retained], pairs+pairs, direct, True, .001)

    def test_recompute_boundary_when_variance_changes(self):
        # Holding the original SD sum fixed would give a different label.
        self.assertGreater(res.contrast(.30101**2, .30**2), .001)
        self.assertLess((.30101**2-.30**2)/(.32+.30), .001)
        with self.assertRaises(ValueError):
            res.contrast(-.01, .10)

    def test_inputs_and_validation(self):
        self.assertEqual(sha256(DATA).hexdigest(), REPLAY['run_sha256'])
        self.assertEqual(sha256(res.SCRIPT.read_bytes()).hexdigest(), RECORD['script_sha256'])
        self.assertEqual(sha256(check.SCRIPT.read_bytes()).hexdigest(), REPLAY['script_sha256'])
        self.assertEqual(sha256(res.PARENT.read_bytes()).hexdigest(), RECORD['parent_sha256'])
        self.assertEqual(sha256(res.fs.RECORD.read_bytes()).hexdigest(), RECORD['predictions_sha256'])
        self.assertTrue(RECORD['retrospective'])
        self.assertLess(REPLAY['max_abs_error'], 1e-8)
        self.assertEqual(sum(r['leaders_checked'] for r in REPLAY['cases']), 240)
        self.assertEqual(sum(r['extension_checked'] for r in REPLAY['cases']), 72)
        for case, replay in zip(RECORD['cases'], REPLAY['cases'], strict=True):
            self.assertLess(case['max_closure'], 1e-8)
            self.assertLess(case['max_prior_error'], 1e-8)
            self.assertLess(max(case['omitted_spin']), 1e-10)
            count = 0
            for point in case['points']:
                for name in ('zero', 'plus'):
                    entry = point[name]
                    count += len(entry['flips'])
                    for choice in ('raw', 'centered'):
                        variance = entry['reference']+entry['frozen']+sum(entry[choice].values())
                        self.assertAlmostEqual(variance, entry['variance'], places=9)
                    self.assertGreater(entry['min_margin'], 1e-8)
            self.assertEqual(count, replay['flips_checked'])

    def test_pair_identity_and_six_term_bound(self):
        for case in RECORD['cases']:
            self.assertLess(case['six_upper'], 0)
            for group in case['shared_kHz'].values():
                self.assertNotEqual(group[0]['transitions'], group[1]['transitions'])
                self.assertAlmostEqual(group[0]['kHz'], group[1]['kHz'], places=8)
            for p in case['points']:
                term = p['plus']['leaders'][0]
                self.assertEqual(term, p['plus']['extension'][0])
                self.assertAlmostEqual(term['kHz'], 29.29024, places=4)
                self.assertLessEqual(p['six_only'], case['six_upper'])
                y, boundary = contributions(p)
                self.assertEqual(sum(y) > boundary, p['d'] > .001)

    def test_peaks_and_false_alarm(self):
        for case in RECORD['cases']:
            points = case['points']
            peaks, alarm = points[:-1], points[-1]
            self.assertEqual([i+1 for i, p in enumerate(peaks) if p['without_29'] > .001], [1, 3])
            self.assertEqual([i+1 for i, p in enumerate(peaks) if p['without_three'] > .001], [3])
            for key, expected in [('plus_beats', []), ('zero_beats', [3]), ('sum', [1, 3]),
                                  ('mean', list(range(1, 8))), ('raw_offset', [1, 2, 3, 4, 6, 7])]:
                self.assertEqual([i+1 for i, p in enumerate(peaks) if p['without'][key] > .001], expected)
            self.assertTrue(all(p['zero']['centered']['difference'] < 0 for p in peaks))
            self.assertGreater(alarm['zero']['centered']['difference'], 0)
            self.assertLess(abs(alarm['d']), .001)
            self.assertGreater(alarm['restore_plus'], .001)
            self.assertGreater(alarm['without']['zero_beats'], .001)
