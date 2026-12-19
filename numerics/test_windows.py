# SPDX-License-Identifier: MIT
"""Offline checks for the one-ion observation-window control."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import clos_ed
from windows import blocks, diagnostics, grid, inputs, propagate, windows
from windows_check import real_trace

RECORD = ROOT/'results/windows/run.json'
RUN = json.loads(RECORD.read_bytes())
CHECK = json.loads((RECORD.parent/'check.json').read_bytes())


class WindowChecks(unittest.TestCase):
    def test_grid_and_estimator(self):
        cfg, _ = inputs()
        self.assertEqual(cfg, RUN['settings'])
        x = grid(cfg)
        self.assertEqual((len(x), x[0], x[-1]), (393216, 1, 3073-1/128))
        np.testing.assert_array_equal(np.diff(x), 1/128)
        for rate in cfg['samples_per_period']:
            rows = windows(x, rate, cfg)
            for w in rows['windows']:
                n = w['periods']*rate
                # A ramp on the half-open grid has known sample moments.
                self.assertEqual(w['count'], n)
                self.assertAlmostEqual(w['mean'], 1+(n-1)/(2*rate))
                self.assertAlmostEqual(w['sd'], np.sqrt(n*(n+1)/12)/rate)
                self.assertAlmostEqual(w['sd0'], np.sqrt((n*n-1)/12)/rate)
        with self.assertRaises(ValueError):
            windows(x[:-1], 64, cfg)
        with self.assertRaises(ValueError):
            windows(x, 63, cfg)
        self.assertIsNone(windows(np.ones_like(x), 64, cfg)['ratio'])

    def test_blocks(self):
        b = blocks(np.array([1., 3., 1., 1., 4., 8., 2., 4.]), 2)
        self.assertEqual(b['strictly_below_first'], 1)
        self.assertAlmostEqual(b['first'], np.sqrt(2))
        self.assertAlmostEqual(b['variance_within'], 12/7)
        self.assertAlmostEqual(b['variance_between'], 2*(1+4+9+0)/7)

    def test_spectral_trace(self):
        cfg, model = inputs()
        x = np.r_[0., 1+np.arange(12*64)/64, 13., 193., 3072+63/64]
        c = cfg['primary_cutoff']
        p, _ = clos_ed._thermal_weights(1, c, model['nbar'])
        for group in RUN['results']:
            f = group['detuning_MHz']
            h = clos_ed.hamiltonian(1, c, model['w'], model['eta1'], model['Om'], f)
            z = propagate(h, p, x/model['Om'])
            reference, _ = clos_ed.evolve(1, c, model['w'], model['eta1'], model['Om'],
                                          f, model['nbar'], x/model['Om'])
            np.testing.assert_allclose(z, reference, rtol=0, atol=1e-8)
            np.testing.assert_allclose(z, real_trace(c, f, x), rtol=0, atol=1e-8)
            case = group['cases'][1]
            self.assertEqual(case['check']['periods'], x[[0, 1, -3, -2, -1]].tolist())
            np.testing.assert_allclose(z[[0, 1, -3, -2, -1]], case['check']['direct'],
                                       rtol=0, atol=1e-8)
            self.assertAlmostEqual(z[1:-3].std(ddof=1), case['blocks']['first'], places=10)

    def test_full_record_and_limits(self):
        cfg, _ = inputs()
        self.assertEqual(CHECK['run_sha256'], sha256(RECORD.read_bytes()).hexdigest())
        self.assertEqual(CHECK['cells'], 180)
        self.assertLess(max(CHECK['max_abs_mean_sd_sd0']), 1e-8)
        self.assertLess(CHECK['max_abs_block_quantile'], 1e-8)
        self.assertEqual(CHECK['matching_block_ranks'], 3)
        for report, name in [(RUN, 'windows.py'), (CHECK, 'windows_check.py')]:
            self.assertEqual(sha256((ROOT/'experiments'/name).read_bytes()).hexdigest(),
                             report['script_sha256'])
        cells = 0
        for group, freq in zip(RUN['results'], cfg['detuning_MHz'], strict=True):
            self.assertEqual(group['detuning_MHz'], freq)
            for name, value in diagnostics(group['cases'], cfg).items():
                self.assertEqual(group[name], value)
            self.assertTrue(all(v['passed'] for v in group['checks'].values()))
            for case, c in zip(group['cases'], cfg['cutoffs'], strict=True):
                self.assertEqual(case['cutoff'], c)
                self.assertAlmostEqual(case['retained'], 1-(4/9)**(c+1))
                self.assertTrue(-1.00000001 <= case['min_z'] <= case['max_z'] <= 1.00000001)
                for s, r in zip(case['series'], cfg['samples_per_period'], strict=True):
                    self.assertEqual(s['rate'], r)
                    start, end = s['windows'][0]['sd'], s['windows'][-1]['sd']
                    self.assertAlmostEqual(s['contrast'], start-end)
                    self.assertAlmostEqual(s['ratio'], start/end)
                    for w, length in zip(s['windows'], cfg['length_periods'], strict=True):
                        self.assertEqual((w['periods'], w['count']), (length, length*r))
                        self.assertAlmostEqual(w['sd0'], w['sd']*np.sqrt(1-1/w['count']))
                        cells += 1
            primary = group['cases'][1]
            b = primary['blocks']
            self.assertEqual((b['count'], b['size']), (256, 768))
            self.assertAlmostEqual(b['variance_within']+b['variance_between'],
                                   primary['series'][2]['windows'][-1]['sd']**2)
        self.assertEqual(cells, 180)

    def test_observed_ordering(self):
        # Exploratory observation after the planned contrasts were evaluated.
        zero, positive, _ = RUN['results']
        for left, right in zip(zero['cases'], positive['cases'], strict=True):
            for a, b in zip(left['series'], right['series'], strict=True):
                for estimator in ('sd', 'sd0'):
                    diff = [v[estimator]-u[estimator]
                            for u, v in zip(a['windows'], b['windows'], strict=True)]
                    self.assertGreater(diff[0], 0)
                    self.assertLess(max(diff[1:]), 0)

    def test_signed_records(self):
        subprocess.run([sys.executable, '-I', 'tools/verify_notes.py',
                        '2026-12-18-windows-plan', '2026-12-18-windows'], cwd=ROOT, check=True)
