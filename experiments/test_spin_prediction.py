# SPDX-License-Identifier: MIT
"""Fast independent audit of sealed regression and score tables."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spin_predict as sp
from spin_score import evaluate
from spin_targets import read_lock, TARGETS


class FrozenPilot(unittest.TestCase):
    def test_partition(self):
        lock = read_lock()
        for field in ('detuning_MHz', 'occupations'):
            train = sp.PLAN['training'][field]
            self.assertTrue(all(v not in train for v in sp.PLAN['test'][field]))
        self.assertTrue(all('target' not in row for row in lock['test']))
        for row in lock['training'] + lock['test']:
            self.assertAlmostEqual(row['R'], row['mean_W']/row['mean_B'], places=13)
        for label in ('early', 'late'):
            lo, hi = sp.PLAN['periods'][label]
            self.assertEqual(len(sp.grid(label, 8)), 8*(hi-lo))
            np.testing.assert_array_equal(sp.grid(label, 16)[:: 2], sp.grid(label, 8))

    def test_augment_and_solve(self):
        lock = read_lock()
        for variant in sp.PLAN['variants']:
            train, test = [[row for row in lock[k] if row['variant']==variant]
                           for k in ('training', 'test')]
            for label, fields in sp.PLAN['features'].items():
                with self.subTest(variant=variant, model=label):
                    x = np.array([[r[f] for f in fields] for r in train+test])
                    x = (x-x[:32].mean(0))/x[:32].std(0)
                    design = np.column_stack((np.ones(len(x)),x))
                    # Independent augmented least squares with an unpenalized constant.
                    penalty = np.eye(len(fields)+1)[1:]*np.sqrt(sp.PLAN['ridge_penalty'])
                    fit = np.vstack([design[:32], penalty])
                    y = [r['target'] for r in train] + [0.]*len(fields)
                    beta = np.linalg.lstsq(fit,y,rcond=None)[0]
                    frozen = [r['predictions'][label] for r in test]
                    np.testing.assert_allclose(design[32:] @ beta, frozen, rtol=0, atol=1e-12)

    def test_replay(self):
        record = json.loads((sp.OUT/'scores.json').read_bytes())
        replay = evaluate()
        def verify(a,b):
            if isinstance(a,dict):
                self.assertEqual(a.keys(), b.keys())
                for k in a:
                    verify(a[k],b[k])
            elif isinstance(a,list):
                for v,w in zip(a,b,strict=True):
                    verify(v,w)
            elif isinstance(a,float):
                self.assertAlmostEqual(a,b,delta=1e-12)
            else:
                self.assertEqual(a,b)
        verify(record,replay)
        self.assertEqual(len(json.loads(TARGETS.read_bytes())['rows']),144)
        for model in ('static','adjusted'):
            self.assertEqual(replay['outcome'][model]['outcome'],'failed')
        first = replay['results']['primary']['comparisons']
        self.assertAlmostEqual(first['static']['gain'], 0.0003116876579, delta=1e-12)
        self.assertAlmostEqual(first['adjusted']['gain'], -0.0000220131492, delta=1e-12)


if __name__ == '__main__':
    unittest.main()
