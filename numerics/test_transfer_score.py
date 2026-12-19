# SPDX-License-Identifier: MIT
"""Fixed pass conditions and separate start/run counts on the new block."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import transfer_score as ts

CFG = json.loads((ROOT/'experiments/protocols/transfer.json').read_bytes())


class ScoringChecks(unittest.TestCase):
    def test_splits_merges_and_false_runs(self):
        actual = np.array([1, 0, 1, 1, 1, 0, 0, 0, 1], bool)
        guess = np.array([1, 1, 1, 0, 1, 0, 1, 0, 0], bool)
        a = ts.overlap(actual, guess)
        self.assertEqual(a['hits_per_actual_run'], [1, 2, 0])
        self.assertEqual(a['hits_per_predicted_run'], [2, 1, 0])
        self.assertEqual(a['runs_hit'], 2)
        self.assertEqual(a['wholly_false_runs'], 1)
        self.assertEqual(a['interval_recall'], 2/3)

    def test_fixed_pass_conditions(self):
        def row(actual, guess):
            y = .002*np.array(guess)
            return ts.score(CFG, .002*np.array(actual), 1., np.array([np.zeros_like(y), y]))
        empty = row([0], [0])
        absent = row([1], [0])
        perfect = row([1], [1])
        self.assertIsNone(empty['recall'])
        self.assertIsNone(empty['precision'])
        self.assertIsNone(absent['precision'])
        self.assertEqual(ts.decision([empty, empty]), 'sensitivity untested')
        self.assertEqual(ts.decision([empty, perfect]), 'pass')
        self.assertEqual(ts.decision([perfect, absent]), 'fail')
        self.assertFalse(row([0], [1])['meets_condition'])
        self.assertTrue(row([1]*10+[0], [0]+[1]*10)['meets_condition'])
        # 90% start recall but only half the actual intervals hit.
        self.assertFalse(row([1]*9+[0, 1], [1]*9+[0, 0])['meets_condition'])

    def test_scores_bound_to_predictions(self):
        saved = json.loads((ts.tr.FOLDER/'scores.json').read_bytes())
        self.assertEqual(saved['settings'], CFG)
        self.assertEqual(saved['script_sha256'], sha256(ts.SCRIPT.read_bytes()).hexdigest())
        self.assertEqual(saved['predictions_sha256'], sha256(ts.RECORD.read_bytes()).hexdigest())
        self.assertEqual(saved['lock_sha256'], sha256(ts.LOCK.read_bytes()).hexdigest())
        self.assertEqual(saved['primary_decision'], saved['cases'][0]['primary_decision'])
        predictions = json.loads(ts.RECORD.read_bytes())['cases']
        for case in saved['cases']:
            for row in case['lengths']:
                c, r, length = case['cutoff'], case['rate'], row['length']
                full = row['actual']
                n = (3072-length)*128
                self.assertEqual(sum(full['counts']), n)
                self.assertEqual(row['verification']['checked_pairs'], n+1)
                for model in row['models']:
                    item, = (v for v in predictions if (v['cutoff'], v['rate'], v['length'], v['k'])
                             == (c, r, length, model['k']))
                    forecast = item['prediction']
                    np.testing.assert_equal(np.sum(model['matrix'], axis=1), full['counts'])
                    np.testing.assert_equal(np.sum(model['matrix'], axis=0), forecast['counts'])
                    self.assertEqual(len(model['hits_per_actual_run']), len(full['runs']))
                    self.assertEqual(len(model['hits_per_predicted_run']), len(forecast['runs']))
                    self.assertEqual(sum(model['hits_per_actual_run']), model['hits'])
                    self.assertEqual(sum(model['hits_per_predicted_run']), model['hits'])
                    self.assertAlmostEqual(model['predicted_fraction'], forecast['positive_fraction'])

    def test_audit_and_primary_decision(self):
        path = ts.tr.FOLDER
        audit = json.loads((path/'audit.json').read_bytes())
        for key, source in [('scores', path/'scores.json'), ('predictions', ts.RECORD),
                            ('script', ROOT/'experiments/transfer_audit.py')]:
            self.assertEqual(audit[key+'_sha256'], sha256(source.read_bytes()).hexdigest())
        self.assertLess(audit['max_abs_error'], CFG['tolerance'])
        n = len(CFG['cutoff_rate'])*len(CFG['lengths'])
        self.assertEqual(audit['target_grids_checked'], n)
        for key in ('prediction_grids_checked', 'confusion_matrices_checked'):
            self.assertEqual(audit[key], n*(len(CFG['budgets'])+1))
        saved = json.loads((path/'scores.json').read_bytes())
        for case in saved['cases']:
            primary = []
            for row in case['lengths']:
                model, = (m for m in row['models'] if m['k'] == CFG['primary_k'])
                positive = row['actual']['counts'][2]
                if positive:
                    expected = (10*model['hits'] >= 9*positive and
                                10*model['hits'] >= 9*(model['hits']+model['false_alarms']) and
                                5*model['runs_hit'] >= 4*len(row['actual']['runs']))
                else:
                    expected = model['false_alarms'] == 0
                self.assertEqual(model['meets_condition'], expected)
                primary.append(model)
            self.assertEqual(ts.decision(primary), case['primary_decision'])
