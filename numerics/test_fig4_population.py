# SPDX-License-Identifier: MIT
"""Offline regression and numerical checks for the Fig. 4 population audit."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from fig4_population import (COLUMNS, EPS, ROUND, audit, factor, fraction,
                             inverse_radii, sequential)


def read(fig):
    name = f'fig{fig}'
    record = json.loads((ROOT/'results/population'/f'{name}.json').read_text())
    script = ROOT/'experiments'/f'{name}_population.py'
    if record['script_sha256'] != sha256(script.read_bytes()).hexdigest():
        raise ValueError('Record from a different script')
    return record


class TestPopulation(unittest.TestCase):
    def test_explicit_probabilities(self):
        q = np.array([.5, .25, .75])
        def probs(c):
            return np.array([np.prod((1-q)*q**k) for k in product(range(c+1), repeat=3)])
        a, b = probs(2), probs(5)
        self.assertAlmostEqual(fraction(q, 2, 1), a.sum())
        self.assertAlmostEqual(fraction(q, 2, limit=5), np.sqrt(a).sum()/np.sqrt(b).sum())
        self.assertAlmostEqual(sequential(q, 2), np.sqrt(a).sum())
        self.assertRaises(ValueError, fraction, q, 5, limit=4)
        self.assertRaises(ValueError, factor, .8, .8)

    def test_population_prediction(self):
        groups = read(4)['series']
        self.assertEqual([s['count'] for s in groups], [19, 23, 11, 14, 15])
        self.assertEqual([s['eth_control']['cutoff'] for s in groups], [20, 20, 16, 8, 5])
        self.assertEqual(sum(s['eth_control']['count'] for s in groups), 103)
        for s in groups:
            nb = np.array(s['nbar'])
            q = nb/(1+nb)
            z = sequential(q, s['limit'])
            for c, target in [(s['cutoff']-1, s['previous']), (s['cutoff'], s['observed']),
                              (s['eth_control']['cutoff'], s['eth_control']['observed'])]:
                self.assertLess(abs(sequential(q, c)/z-target), 1e-13)
                self.assertLess(abs(fraction(q, c, limit=s['limit'])-target), 2e-10)
            self.assertAlmostEqual(s['factor'], factor(s['previous'], s['last']))
        five = groups[-1]
        self.assertAlmostEqual(five['ordinary_last'], .9345252679585405)
        self.assertAlmostEqual(five['observed'], .6428828883865063)
        for key in ['49', '51']:
            self.assertGreater(abs(five['nearby_limits'][key]-five['observed']), 1e-5)

    def test_inverse_branches(self):
        # A declining pair gives a negative secant shift but a positive width.
        direct, signed, constrained = inverse_radii(4., 3., 1., 1., 2.)
        self.assertEqual(signed, 0)
        self.assertGreater(min(direct, constrained), 0)
        # Least squares with a nonnegative slope gives the constant 3.5.
        direct, signed, constrained = inverse_radii(4., 3., 3.25, .125, 2.)
        self.assertEqual(constrained, 0)
        self.assertGreater(min(direct, signed), 0)
        self.assertEqual(inverse_radii(3., 3., 3., 0., 2.), (0., 0., 0.))

    def test_all_endpoints(self):
        result = read(4)
        self.assertEqual(result['columns'], COLUMNS)
        groups = result['series']
        self.assertEqual([g['scores']['secant']['joint_hits'] for g in groups], [12, 17, 7, 14, 15])
        self.assertEqual([g['scores']['constrained']['joint_hits'] for g in groups], [12, 17, 10, 14, 15])
        misses = []
        for g in groups:
            rows = np.array(g['rows'])
            freq, u, v, center, width = rows[:, :5].T
            np.testing.assert_allclose(center-2*width, v, atol=1e-12, rtol=0)
            out = audit(freq, u, v, center, width, g['factor'], g['ordinary_factor'])
            np.testing.assert_allclose(out['rows'], rows, atol=1e-12, rtol=0)
            self.assertEqual(g['joint_with_rounding'], out['joint_with_rounding'])
            misses.extend((g['N'], x) for x in freq[rows[:, -1] > ROUND+EPS])
            if g['N'] <= 2:
                full = np.array(g['unrounded_replay']['rows'])
                np.testing.assert_array_equal(np.round(full[:, :3], 3), rows[:, :3])
                self.assertTrue(np.all(np.max(abs(full[:, 3:]), axis=1) > 1e-6))
        self.assertEqual(misses, [(1, 1.8), (2, .7)])
        for k, count in [('positive', 76), ('signed', 77), ('constrained', 80)]:
            self.assertEqual(sum(g['joint_with_rounding'][k] for g in groups), count)
        self.assertGreater(groups[-1]['scores']['ordinary']['center_max_abs'], 7.6)

    def test_other_figures(self):
        six = read(6)
        n, c, x, half, finite, ordinary = np.array(six['rows']).T
        self.assertEqual(len(x), 79)
        np.testing.assert_allclose(half, (1-2**(-(c+1)/2))**n, atol=1e-14, rtol=0)
        np.testing.assert_allclose(ordinary, (1-2**(-c-1))**n, atol=1e-14, rtol=0)
        self.assertLess(max(abs(finite-x)), 4e-6)
        self.assertGreater(min(abs(ordinary-x)), 5e-6)
        one = read(1)
        self.assertEqual(one['author_pdf'], six['author_pdf'])
        t = np.array(one['rows'])
        self.assertEqual(len(t), 15)
        self.assertLess(max(abs(t[:, 7]-t[:, 5])), .0007)
        self.assertLess(max(abs(t[:, 8]-t[:, 6])), .0004)
        self.assertGreater(max(abs(t[:, 3]-t[:, 5])), 6.79)

    def test_population_note(self):
        subprocess.run([sys.executable, '-I', 'tools/verify_notes.py', '2026-12-18-population'],
                       cwd=ROOT, check=True)
