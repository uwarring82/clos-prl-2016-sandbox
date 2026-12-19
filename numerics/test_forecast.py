# SPDX-License-Identifier: MIT
"""Offline regression and synthetic tests for the three-beat prediction."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import forecast
from forecast_check import coefficients
from forecast_score import confusion, frozen, measures, RECORD
from windows_check import real_trace

SCORES = RECORD.with_name('scores.json')
S = json.loads(SCORES.read_bytes())
M = json.loads(RECORD.with_name('miss.json').read_bytes())


class ForecastChecks(unittest.TestCase):
    def test_pins_and_centers(self):
        cfg, cases = frozen()
        self.assertEqual(S['predictions_sha256'], sha256(RECORD.read_bytes()).hexdigest())
        self.assertEqual(M['scores_sha256'], sha256(SCORES.read_bytes()).hexdigest())
        files = S['scripts'] | {'forecast_miss.py': M['script_sha256']}
        for name, digest in files.items():
            self.assertEqual(sha256((ROOT/'experiments'/name).read_bytes()).hexdigest(), digest)
        for case in cases:
            r = case['rate']
            centers = np.arange(1, 3002)+36-1/(2*r)
            for length in cfg['lengths']:
                u = forecast.starts(cfg, length)
                np.testing.assert_array_equal(u+(length-1/r)/2, centers)
                self.assertGreaterEqual(u[0], 1)
                self.assertLessEqual(u[-1]+length, 3073)
        with self.assertRaises(ValueError):
            forecast.starts(cfg, 48)

    def test_forecast_transfer_and_independent_coefficients(self):
        cfg, cases = frozen()
        _, old = forecast.inputs()
        for case, source in zip(cases, old, strict=True):
            replay = forecast.predict(cfg, source)
            for row, check in zip(case['predictions'], replay['predictions'], strict=True):
                c = [complex(*t['coefficient']) for t in row['terms']]
                self.assertEqual(row['counts_negative_tie_positive'], check['counts_negative_tie_positive'])
                self.assertAlmostEqual(row['spread'], check['spread'], places=11)
                np.testing.assert_allclose(c, coefficients(case['cutoff'], case['rate'], row['length']),
                                           atol=cfg['coefficient_tolerance'], rtol=0)
                for term, actual in zip(row['terms'], check['terms'], strict=True):
                    np.testing.assert_allclose(term['coefficient'], actual['coefficient'], rtol=0, atol=1e-12)

    def test_counts_orientation_boundaries_and_empty_classes(self):
        d = np.array([-.02, -.001, .001, .002, .003, .005])
        p = np.array([.002, 0, -.01, .01, 0, 0])
        score = confusion(d, p, .001)
        self.assertEqual(score['matrix'], [[0, 0, 1], [1, 1, 0], [0, 2, 1]])
        self.assertEqual(score['precision'], .5)
        self.assertEqual(score['recall'], 1/3)
        empty = confusion([-.1], [-.1], .001)
        self.assertIsNone(empty['precision'])
        self.assertIsNone(empty['recall'])
        for bad in ([], [0], [np.nan]*6):
            with self.assertRaises(ValueError):
                confusion(d, bad, .001)

    def test_spread_and_shape_are_distinct(self):
        v = np.array([-.4, 0., .4])
        m = measures(1-v, v, v.std()/2)
        self.assertAlmostEqual(m['relative_error'], 0)
        self.assertAlmostEqual(m['baseline_error'], -.5)
        self.assertAlmostEqual(m['pearson'], -1)
        self.assertAlmostEqual(m['centered_relative_rms'], 2)
        with self.assertRaises(ValueError):
            measures(v, np.ones_like(v), 1)

    def test_scores_against_frozen_predictions(self):
        cfg, cases = frozen()
        for case, result in zip(cases, S['cases'], strict=True):
            self.assertEqual((result['cutoff'], result['rate']), (case['cutoff'], case['rate']))
            self.assertLess(result['max_reference_error'], cfg['replay_tolerance'])
            self.assertTrue(result['all_within_limit'])
            self.assertEqual(result['spread_directions'], {'predicted': [-1]*3, 'target': [-1]*3})
            errors = []
            for row, scored in zip(case['predictions'], result['lengths'], strict=True):
                self.assertEqual(row['length'], scored['length'])
                self.assertLess(max(scored['max_error_zero_positive_difference']), cfg['replay_tolerance'])
                table = np.array(scored['classes']['matrix'])
                self.assertEqual(table.sum(), 3001)
                self.assertEqual(table.sum(axis=0).tolist(), row['counts_negative_tie_positive'])
                m = scored['scores']
                error = row['spread']/m['target']-1
                self.assertAlmostEqual(error, m['relative_error'], places=12)
                self.assertLessEqual(abs(error), cfg['relative_error_limit'])
                self.assertAlmostEqual(row['inverse_length']/m['target']-1, m['baseline_error'])
                errors.append([abs(error), abs(m['baseline_error'])])
            np.testing.assert_allclose(np.mean(errors, axis=0), [result['mean_absolute_relative_error'],
                                       result['baseline_mean_absolute_relative_error']], rtol=0, atol=1e-12)
        self.assertAlmostEqual(S['cases'][0]['mean_absolute_relative_error'], .02628730237)
        self.assertAlmostEqual(S['cases'][0]['baseline_mean_absolute_relative_error'], .28294733816)

    def test_missed_reversal_in_direct_slices(self):
        self.assertTrue(M['exploratory'])
        for row in M['cases']:
            r = row['rate']
            self.assertEqual((row['anchor'], row['start']), (114, 120))
            x, d, p = np.array(row['neighbors']).T
            np.testing.assert_array_equal(x, 119+np.arange(129)/64)
            self.assertEqual(int(sum(d > .001)), 41)
            self.assertTrue(np.all(p < -.001))
            self.assertAlmostEqual(d[64]-p[64], row['correction_zero']+row['correction_positive'])
            times = 120+np.arange(60*r)/r
            direct = [real_trace(row['cutoff'], f, times).std(ddof=1) for f in (0., .7)]
            self.assertAlmostEqual(direct[1]-direct[0], d[64], places=9)
