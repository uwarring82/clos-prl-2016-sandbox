# SPDX-License-Identifier: MIT
"""Retrospective checks of the locked proxy and each SD substitution."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import reversal as rev
import reversal_check as independent
from forecast_score import frozen

FOLDER = ROOT/'results/reversal'
DATA = (FOLDER/'run.json').read_bytes()
RUN = json.loads(DATA)
CHECK = json.loads((FOLDER/'check.json').read_bytes())


class RetrospectiveChecks(unittest.TestCase):
    def test_signed_corrections_and_strict_threshold(self):
        # Actual differences all 3, proxy always 0. Single substitutions
        # can hit separately. Equality with the band is a tie.
        sd = np.array([[6., 4., 7., 8.], [9., 7., 10., 11.]])
        curves = rev.series(sd, [8., 7.], np.full(4, 8.))
        np.testing.assert_array_equal(curves['restore_plus'], [1, -1, 2, 3])
        np.testing.assert_array_equal(curves['restore_zero'], [2, 4, 1, 0])
        stats = rev.corrections(curves, 1.)
        self.assertEqual(stats['single_repair_hits'], [[0, 2], [2, 0]])
        self.assertEqual(stats['plus']['min'], -1)
        self.assertEqual(stats['zero']['mean'], 1.75)
        self.assertIsNone(rev.corrections(curves, 3.))
        with self.assertRaises(ValueError):
            rev.series(sd, [8., 7.], np.ones(3))

    def test_endpoints_and_interval_overlap(self):
        x = np.arange(9)
        d = np.array([3., 1., 0., 2., 4., 0., 0., 0., 3.])
        guess = np.array([0., 1., 3., 3., 0., 0., 0., 0., 3.])
        rows = rev.interval_summary(x, dict(full=d, proxy=guess), 1.)
        self.assertEqual([r['peak_start'] for r in rows], [0, 4, 8])
        scores = rev.performance(x, guess, d, 1., 2, rows, 'proxy')
        self.assertEqual(scores['intervals_hit'], 2)
        self.assertEqual(scores['full']['hits'], 1)
        self.assertEqual(scores['full']['misses'], 2)
        self.assertEqual(scores['matched']['misses'], 1)
        self.assertEqual(scores['matched']['false_alarms'], 1)
        self.assertEqual(np.sum(scores['matched']['matrix']), 4)
        self.assertEqual(scores['endpoint'], 3.)

    def test_independent_combs_and_ties(self):
        rng = np.random.default_rng(42)
        z = rng.normal(size=5*128)
        for rate in (64, 128):
            sd = independent.sample_sd(z, rate, 2)
            direct = [z[i:i+256:128//rate].std(ddof=1) for i in range(len(z)-255)]
            np.testing.assert_allclose(sd, direct, atol=1e-14, rtol=0)
        a = np.array([-.002, -.001, .001, .002])
        self.assertEqual(independent.confusion(a, a[::-1])['matrix'],
                         [[0, 0, 1], [0, 2, 0], [1, 0, 0]])

    def test_records_and_locked_settings(self):
        plan, _ = frozen()
        self.assertTrue(RUN['retrospective'])
        self.assertEqual(CHECK['run_sha256'], sha256(DATA).hexdigest())
        self.assertEqual(CHECK['confusion_matrices_checked'], 36)
        self.assertLess(max(v['max_abs_error'] for v in CHECK['cases']), 1e-8)
        self.assertEqual(RUN['predictions_sha256'], CHECK['predictions_sha256'])
        self.assertEqual(RUN['predictions_sha256'], sha256(rev.fs.RECORD.read_bytes()).hexdigest())
        self.assertEqual(RUN['phase_sha256'], sha256(rev.PHASE.read_bytes()).hexdigest())
        self.assertEqual(plan['cutoff_rate'], [[c['cutoff'], c['rate']] for c in RUN['cases']])
        for script, digest in (RUN['scripts'] | {'reversal_check.py': CHECK['script_sha256']}).items():
            self.assertEqual(sha256((ROOT/'experiments'/script).read_bytes()).hexdigest(), digest)

    def test_classification_and_bounds(self):
        for case in RUN['cases']:
            short, long = case['lengths']
            self.assertEqual([short['total'], long['total']], [385536, 384000])
            self.assertEqual([len(short['intervals']), len(long['intervals'])], [7, 0])
            for row in (short, long):
                self.assertEqual(row['matched_integer_count'], 3001)
                self.assertLess(row['bounds']['proxy']['triangle_upper'], -.001)
                self.assertLess(row['bounds']['restore_zero']['triangle_upper'], .001)
                for name, result in row['models'].items():
                    bound = row['bounds'][name]
                    self.assertEqual(bound['unresolved_cells'], 0)
                    self.assertEqual(bound['extra_runs'], 0)
                    self.assertEqual(bound['detected_crossings'], 2*len(result['alarms']))
                    self.assertLess(result['endpoint'], .001)
                    self.assertEqual(np.sum(result['matched']['matrix']), 384000)
                    if name != 'restore_plus' or row['length'] == 72:
                        self.assertLess(bound['max_upper'], 0)
                        self.assertIsNone(result['full']['precision'])
                        self.assertEqual(result['full']['recall'], None if row == long else 0.)
            model = short['models']['restore_plus']
            hits, false = (41, 50) if case['rate'] == 64 else (40, 49)
            self.assertEqual(model['intervals_hit'], 1)
            self.assertEqual([r['hits']['restore_plus'] for r in short['intervals']],
                             [0, 0, hits, 0, 0, 0, 0])
            self.assertEqual(model['full']['matrix'][0][2], 0)
            self.assertEqual(model['full']['matrix'][1][2], false)
            self.assertEqual(short['corrections']['single_repair_hits'], [[190-hits, 0], [hits, 0]])
            self.assertIsNone(long['corrections'])
