# SPDX-License-Identifier: MIT
"""Regression checks for the start-phase grid and the separate shift audit."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from phase import by_phase, counts, inputs, runs, sliding, summarize
from phase_shift import hit_counts
from windows_check import real_trace

FOLDER = ROOT/'results/phase'
RUN = json.loads((FOLDER/'run.json').read_bytes())
SHIFTS = json.loads((FOLDER/'shifts.json').read_bytes())


class PhaseChecks(unittest.TestCase):
    def test_strided_sd_including_final_window(self):
        z = np.sin(np.arange(9*16)*.31)+.17
        for r in (4, 8, 16):
            for length in (1, 3, 9):
                expected = [z[i:i+length*16:16//r].std(ddof=1)
                            for i in range(len(z)-length*16+1)]
                for reverse in (True, False):
                    a = sliding(z, 16, r, length, reverse)
                    np.testing.assert_allclose(a, expected, atol=1e-12, rtol=0)
        for args in [(16, 3, 1), (16, 8, 10), (16, 1, 1), (16, 0, 3), (16, 32, 1)]:
            with self.assertRaises(ValueError):
                sliding(z, *args)

    def test_closed_runs_and_unweighted_endpoint(self):
        d = np.array([2., 0, 0, 2, 2, 2, 0, 0, 2])
        self.assertEqual(runs(d > 1), [(0, 0), (3, 5), (8, 8)])
        self.assertEqual(runs(d < 0), [])
        self.assertEqual(runs(d >= 0), [(0, 8)])
        self.assertEqual(counts(np.array([-1., 1., 2.]), 1), dict(total=3, positive=1, tied=2))
        row = by_phase(d, 4, 1.)
        self.assertEqual(row['anchors'], 2)
        self.assertEqual(row['counts'], [2, 1, 0, 1])
        self.assertEqual(row['pooled_fraction'], .5)
        self.assertEqual(row['endpoint_d'], 2.)
        with self.assertRaises(ValueError):
            by_phase(d[:-1], 4, 1.)

    def test_hits_are_distinct_from_coarse_runs(self):
        # The coarse grid joins two separate narrow positive runs.
        cfg = dict(first_start=1, start_divisions=[1, 2, 4], known_region_60=[1, 2],
                   lengths=[72], band=.001, other_bands=[])
        d = np.array([1., 0., 0., 0., 1., 0., 0., 0., 0.])
        row = summarize(cfg, 72, d)
        self.assertEqual(row['grids'][0]['apparent_runs'], 1)
        self.assertEqual(row['grids'][0]['fine_runs_hit'], 2)
        self.assertEqual(row['phase_run_hits'], [2, 0, 0, 0])
        self.assertEqual([r['samples'] for r in row['runs']], [1, 1])
        np.testing.assert_array_equal(hit_counts([(2, 3), (4, 4), (5, 11)], 4), [2, 1, 2, 2])

    def test_provenance_and_replay_errors(self):
        cfg, _, _ = inputs()
        self.assertEqual(cfg, RUN['settings'])
        self.assertEqual(SHIFTS['run_sha256'], sha256((FOLDER/'run.json').read_bytes()).hexdigest())
        scripts = RUN['scripts'] | {'phase_shift.py': SHIFTS['script_sha256']}
        for name, digest in scripts.items():
            self.assertEqual(sha256((ROOT/'experiments'/name).read_bytes()).hexdigest(), digest)
        count = 0
        for case in RUN['cases']:
            self.assertLess(np.diff(case['reference_sd']).item(), -cfg['band'])
            for row in case['lengths']:
                v = row['verification']
                self.assertLess(max(v['max_error_zero_positive_difference']), cfg['tolerance'])
                self.assertLess(v['max_direct_error'], cfg['tolerance'])
                count += v['checked_pairs']
                if row['prior']:
                    self.assertLess(row['prior']['max_error'], cfg['tolerance'])
        self.assertEqual(count, 3078152)

    def test_grid_closure_and_crossings(self):
        for case in RUN['cases']:
            short, long = case['lengths']
            for row in (short, long):
                phases = row['full']
                self.assertEqual(phases['anchors'], 3072-row['length'])
                self.assertEqual(row['matched']['anchors'], 3000)
                self.assertLess(phases['endpoint_d'], -.001)
                self.assertEqual(row['matched']['counts'], phases['counts'])
                self.assertEqual(row['phase_run_hits'], phases['counts'])
                self.assertEqual(sum(r['samples'] for r in row['runs']), sum(phases['counts']))
                self.assertEqual(row['bounds']['unresolved_cells'], 0)
                self.assertEqual(row['bounds']['extra_runs'], 0)
                for grid in row['grids']:
                    stride = 128//grid['divisions']
                    self.assertEqual(sum(phases['counts'][::stride]), grid['positive'])
            self.assertEqual(np.bincount(short['phase_run_hits']).tolist(), [0, 79, 36, 13])
            self.assertEqual([r['fine_runs_hit'] for r in short['grids']], [1, 2, 4, 7, 7, 7, 7, 7])
            self.assertEqual(short['outside_prior_runs'], 5)
            self.assertEqual(short['outside_prior_samples'], 109)
            self.assertEqual(short['bounds']['detected_crossings'], 14)
            self.assertLess(short['full']['integer_fraction'], short['bounds']['fraction_lower'])
            self.assertEqual(long['runs'], [])
            self.assertLess(long['bounds']['max_upper'], -.001)
            self.assertEqual(long['bounds']['fraction_upper'], 0.)

    def test_boundary_signs_and_shift_bounds(self):
        for case, shifted in zip(RUN['cases'], SHIFTS['cases'], strict=True):
            self.assertEqual((case['cutoff'], case['rate']), (shifted['cutoff'], shifted['rate']))
            g = {r['divisions']: r for r in shifted['grids']}
            self.assertEqual(g[1]['max_hits_bounds'], [3, 3])
            self.assertEqual(g[16]['min_hits_bounds'], [6, 6])
            self.assertEqual(g[16]['original_grid_hits'], [7]*8)
            self.assertEqual(g[32]['min_hits_bounds'], [7, 7])
            self.assertEqual(g[32]['fraction_all_bounds'], [1., 1.])
            intervals = shifted['intervals']
            self.assertLess(min(i['width_upper'] for i in intervals), 1/16)
            self.assertGreater(min(i['width_lower'] for i in intervals), 1/32)
        # Recompute signs around all 14 primary crossings from direct samples.
        x = np.array([r['entry']+r['exit'] for r in SHIFTS['cases'][0]['intervals']])
        grid = x[..., None]+np.arange(60*64)/64
        sd = [real_trace(30, det, grid.ravel()).reshape(grid.shape).std(axis=2, ddof=1)
              for det in (0., .7)]
        np.testing.assert_array_equal(sd[1]-sd[0] > .001, np.tile([False, True, True, False], (7, 1)))
