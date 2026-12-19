# SPDX-License-Identifier: MIT
"""Checks for the 60-period full-grid subtraction."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import residual_grid as rg


class GridChecks(unittest.TestCase):
    def test_subtraction_and_half_open_overlap(self):
        changed = rg.subtract(np.array([[2., 2.], [3., 3.]]), np.array([5., -7.]))
        np.testing.assert_array_equal(changed, [0., 2.])
        with self.assertRaises(ValueError):
            rg.subtract(np.array([[0.], [1.]]), np.array([1.1]))
        # One changed run bridges two original intervals, with a tie in
        # the original at 2. The final start is checked but excluded.
        a = np.array([0., 2., 1., 2., 2., 0., 0., 2.])
        b = np.array([1., 2., 3., 2., 1., 0., 0., 2.])
        row = rg.summarize(np.arange(8), a, b, 1.)
        self.assertEqual(row['by_interval'], [1, 1])
        self.assertEqual(row['new'], 1)
        self.assertEqual(row['endpoint_d'], 2.)
        self.assertEqual(len(row['runs']), 1)
        self.assertEqual(row['runs'][0]['original_d'], 1.)

    def test_grid_record(self):
        record = json.loads((ROOT/'results/residual/grid.json').read_bytes())
        self.assertEqual(record['script_sha256'], sha256(rg.SCRIPT.read_bytes()).hexdigest())
        self.assertEqual(record['reversal_sha256'], sha256(rg.PRIOR.read_bytes()).hexdigest())
        self.assertEqual([(r['cutoff'], r['rate']) for r in record['cases']],
                         [(30, 64), (30, 128), (40, 64)])
        for row in record['cases']:
            self.assertEqual((row['total'], sum(row['original'])), (385536, 190))
            self.assertLess(row['max_abs_error'], 1e-8)
            one, three = row['without_29'], row['without_three']
            self.assertEqual(one['by_interval'], [25 if row['rate'] == 64 else 26, 0, 24, 0, 0, 0, 0])
            self.assertEqual(three['by_interval'], [0, 0, 15, 0, 0, 0, 0])
            self.assertEqual((one['new'], three['new']), (0, 16))
            self.assertEqual((one['intervals_hit'], three['intervals_hit']), (2, 1))
            for variant in (one, three):
                self.assertLess(variant['endpoint_d'], 0)
                self.assertGreater(variant['closest_to_band'], 1e-8)
                self.assertEqual(variant['surviving']+variant['new'],
                                 sum(r['samples'] for r in variant['runs']))
