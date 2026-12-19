# SPDX-License-Identifier: MIT
"""Selection, absolute clock and signed prediction controls."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from spectral import Spectrum
import transfer as tr
import transfer_select as select


class ForecastTests(unittest.TestCase):
    def test_order_and_power(self):
        s = Spectrum(np.array([2., 1., 1., 3., 1.]), np.array([1., -1j, 1., 2., 1.]),
                     np.array([[0, 3], [1, 3], [1, 2], [0, 5], [0, 1]]), 0., 5)
        entry = select.select(s, [1, 2, 4, 5])
        self.assertEqual(entry['fractions']['1'], .5)
        lines = select.unpack(entry, 4)
        np.testing.assert_array_equal(lines.indices, [[0, 5], [0, 1], [1, 2], [1, 3]])
        np.testing.assert_equal(lines.c[-1], -1j)
        with self.assertRaises(ValueError):
            select.unpack(entry, 6)

    def test_absolute_clock_and_envelope(self):
        cfg = {'test_block': [11, 17], 'divisions': 8}
        x = tr.clock(cfg)
        s = Spectrum(np.array([.03, .14]), np.array([.08+.05j, .13j]),
                     np.array([[0, 1], [1, 2]]), 0., 2)
        z = tr.signal(s, x)
        self.assertEqual((x[0], x[-1]), (11, 16.875))
        np.testing.assert_allclose(z, .16*np.cos(2*np.pi*.03*x)-.1*np.sin(2*np.pi*.03*x)
                                   -.26*np.sin(2*np.pi*.14*x), atol=1e-14)
        var = tr.phase.sliding(z, 8, 4, 2)**2
        bound = select.envelope(s, 4, 2)
        self.assertGreaterEqual(var.min(), bound['low'])
        self.assertLessEqual(var.max(), bound['high'])

    def test_ties_last_start_and_hash(self):
        cfg = dict(test_block=[5, 8], divisions=2, band=1.)
        sd = np.array([[2.]*7, [3., 0., 1., 4., 5., 1., 6.]])
        row = tr.describe(cfg, sd)
        self.assertEqual(row['counts'], [1, 3, 2])
        self.assertEqual(row['maximum'], dict(start=7., d=3.))
        self.assertEqual(row['runs'][0]['first'], 6.5)
        self.assertEqual(row['endpoint_d'], 4.)
        self.assertEqual(row['labels_sha256'], sha256(bytes([1, 0, 1, 2, 2, 1, 2])).hexdigest())

    def test_records(self):
        cfg, selected, _ = tr.inputs()
        saved = json.loads((tr.FOLDER/'predictions.json').read_bytes())
        self.assertEqual(selected['script_sha256'], sha256(select.SCRIPT.read_bytes()).hexdigest())
        self.assertEqual(saved['selection_sha256'], sha256(tr.SELECTION.read_bytes()).hexdigest())
        self.assertEqual(saved['script_sha256'], sha256(tr.SCRIPT.read_bytes()).hexdigest())
        rows = saved['cases']
        keys = [(a['cutoff'], a['rate'], a['length'], a['k']) for a in rows]
        self.assertEqual(keys, [(c, r, length, k) for c, r in cfg['cutoff_rate']
                                for k in [0]+cfg['budgets'] for length in cfg['lengths']])
        for a in rows:
            n = (3072-a['length'])*128
            self.assertEqual(sum(a['prediction']['counts']), n)
            if a['k']:
                self.assertEqual(a['validation']['checked_starts'], n+1)
                self.assertLess(a['validation']['max_abs_error'], cfg['tolerance'])
            else:
                self.assertLess(a['prediction']['maximum']['d'], -.001)
