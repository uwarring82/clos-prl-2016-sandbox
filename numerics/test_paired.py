# SPDX-License-Identifier: MIT
"""Offline verification of paired one-ion windows, including boundary cases."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from paired import classes, counts, inputs, pair_sd, rolling_sd
from paired_followup import differences
from windows_check import real_trace

FOLDER = ROOT/'results/paired'
RUN = json.loads((FOLDER/'run.json').read_bytes())
EXTRA = json.loads((FOLDER/'followup.json').read_bytes())


class PairedChecks(unittest.TestCase):
    def test_closed_band(self):
        eps = .001
        outer = np.nextafter(eps, np.inf)
        d = [-outer, -eps, 0, eps, outer]
        np.testing.assert_array_equal(classes(d, eps), [-1, 0, 0, 0, 1])
        self.assertEqual(counts(d, eps), dict(pairs=5, positive=1, near_tie=3, negative=1,
                                              positive_fraction=.2))
        for bad in ([], [np.nan], [np.inf], [[1], [2]]):
            with self.assertRaises(ValueError):
                counts(bad, eps)
        with self.assertRaises(ValueError):
            classes(d, -.001)

    def test_rolling_against_direct_slices(self):
        t = np.arange(31*8)/8
        z = np.sin(t/3)+.2
        for length in (1, 12, 31):
            a = pair_sd([z, 2*z], 8, length)
            expected = np.array([z[8*i:8*(i+length)].std(ddof=1) for i in range(32-length)])
            np.testing.assert_allclose(a[:, 0], expected, atol=1e-12, rtol=0)
            np.testing.assert_allclose(a[:, 2], expected, atol=1e-12, rtol=0)
        np.testing.assert_array_equal(rolling_sd(np.ones(32), 8, 2), [0, 0, 0])
        for bad in (0, 32):
            with self.assertRaises(ValueError):
                rolling_sd(z, 8, bad)
        with self.assertRaises(ValueError):
            rolling_sd(z[:-1], 8, 12)

    def test_primary_chronology(self):
        cfg, parent, _, earlier = inputs()
        self.assertEqual(cfg, RUN['settings'])
        a = RUN['primary']
        start, zero, positive, d = np.array(a['rows']).T
        np.testing.assert_array_equal(start, 1+12*np.arange(256))
        np.testing.assert_allclose(d, positive-zero, atol=1e-14, rtol=0)
        for i, series in enumerate((zero, positive)):
            prev = earlier['results'][i]['cases'][1]['blocks']
            np.testing.assert_allclose(np.percentile(series, [0, 10, 50, 90, 100]),
                                       prev['min_p10_p50_p90_max'], rtol=0, atol=1e-8)
            self.assertEqual(int(sum(series < series[0])), prev['strictly_below_first'])
        self.assertEqual(counts(d, .001), a['counts'])
        self.assertEqual(counts(d[1:], .001), a['excluding_first'])
        self.assertEqual([a['counts'][key] for key in ('positive', 'near_tie', 'negative')],
                         [87, 1, 168])
        self.assertEqual(start[abs(d) <= .001].tolist(), [697])
        self.assertEqual([counts(d, eps)['positive'] for eps in cfg['other_bands']], [87, 85])
        # Regenerate four complete pairs without the rolling-moment estimator.
        rate = parent['primary_samples_per_period']
        x = 1+np.arange(rate*48)/rate
        traces = [real_trace(30, f, x) for f in (0, .7)]
        np.testing.assert_allclose(differences(traces, rate, 12)[[0, 12, 24, 36]], d[:4],
                                   atol=1e-9, rtol=0)

    def test_refinements(self):
        table = RUN['numerics']
        rows = np.array(RUN['primary']['rows'])
        d = rows[:, 3]
        refined = []
        self.assertEqual(len(table['cases']), 12)
        for case in table['cases']:
            self.assertLess(case['long_difference'], -.001)
            self.assertAlmostEqual(case['long_difference'], case['long_sd'][1]-case['long_sd'][0])
            self.assertTrue(case['long_negative'])
            v = np.array(case['differences'])
            self.assertEqual(v.shape, d.shape)
            self.assertEqual(case['counts'], counts(v, .001))
            self.assertAlmostEqual(case['max_change'], max(abs(v-d)))
            change = classes(v, .001) != classes(d, .001)
            self.assertEqual(int(change.sum()), case['changed'])
            self.assertEqual(case['opposite'], 0)
            self.assertFalse(np.any(classes(v, .001)*classes(d, .001) < 0))
            if case['cutoff'] >= 30 and case['rate'] >= 64:
                self.assertFalse(np.any(change))
                refined.append(v > .001)
            if 'sensitivity' in case:
                self.assertLess(case['max_change'], case['sensitivity']['limit'])
                self.assertFalse(case['sensitivity']['flagged'])
        self.assertEqual(len(refined), 4)
        self.assertEqual(table['positive_in_all_four'], int(np.all(refined, axis=0).sum()))
        self.assertEqual(table['positive_in_any_four'], int(np.any(refined, axis=0).sum()))

    def test_offsets_and_lengths(self):
        self.assertEqual([r['offset'] for r in RUN['offsets']], list(range(12)))
        self.assertEqual([r['pairs'] for r in RUN['offsets']], [256]+[255]*11)
        for key in ('positive', 'negative', 'near_tie', 'pairs'):
            self.assertEqual(sum(r[key] for r in RUN['offsets']),
                             RUN['durations'][0]['integer_starts'][key])
        for row, npos in zip(RUN['durations'], (989, 3, 0, 0), strict=True):
            self.assertEqual(row['disjoint']['pairs'], 3072//row['length'])
            self.assertEqual(row['disjoint']['positive'], 87 if row['length'] == 12 else 0)
            self.assertEqual(row['integer_starts']['pairs'], 3073-row['length'])
            self.assertEqual(row['integer_starts']['positive'], npos)
        self.assertTrue(EXTRA['exploratory'])
        for case in EXTRA['cases']:
            self.assertEqual([i for i, d in case['above_band'] if d > .001], [520, 699, 1486])
            self.assertEqual(case['counts']['positive'], 3)
        self.assertLess(RUN['earlier_sd_max_error'], 1e-8)
        self.assertEqual([r['pairs'] for r in RUN['independent']], [3061, 3025, 2881, 2305, 1])
        self.assertLess(max(r['max_error'] for r in RUN['independent']), 1e-8)

    def test_provenance(self):
        self.assertEqual(EXTRA['run_sha256'], sha256((FOLDER/'run.json').read_bytes()).hexdigest())
        for result, name in [(RUN, 'paired.py'), (EXTRA, 'paired_followup.py')]:
            self.assertEqual(result['script_sha256'],
                             sha256((ROOT/'experiments'/name).read_bytes()).hexdigest())
        subprocess.run([sys.executable, '-I', 'tools/verify_notes.py',
                        '2026-12-18-paired-plan', '2026-12-18-paired'], cwd=ROOT, check=True)
