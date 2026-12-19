# SPDX-License-Identifier: MIT
"""Regression and reconstruction checks for the spectral window study."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
import spectral as sp
from spectral_plot import at_center, exceptions
from spectral_study import inputs, share, spectra_for
from windows_check import real_trace

FOLDER = ROOT/'results/spectral'
RUN = json.loads((FOLDER/'run.json').read_bytes())
CHECK = json.loads((FOLDER/'check.json').read_bytes())


class SpectralStudyChecks(unittest.TestCase):
    def test_pins_and_independent_replay(self):
        cfg, _, _, _ = inputs()
        self.assertEqual(cfg, RUN['settings'])
        self.assertEqual(CHECK['run_sha256'], sha256((FOLDER/'run.json').read_bytes()).hexdigest())
        scripts = dict(RUN['scripts'], **{'spectral_check.py': CHECK['script_sha256']})
        for name, digest in scripts.items():
            self.assertEqual(sha256((ROOT/'experiments'/name).read_bytes()).hexdigest(), digest)
        for settings, case, replay in zip(cfg['cutoff_rate'], RUN['cases'], CHECK['cases'], strict=True):
            for row in (case, replay):
                self.assertEqual([row['cutoff'], row['rate']], settings)
            self.assertEqual(replay['ranks_checked'], 10)
            self.assertLess(max(replay['max_abs_error'].values()), cfg['replay_tolerance'])
            self.assertEqual([r['counts']['pairs'] for r in case['checks']], [3061, 3025, 1])
            for row in case['checks']:
                self.assertLess(max(row['max_error_zero_positive_difference']), cfg['replay_tolerance'])
            for item in case['spectra']:
                self.assertLessEqual(item['omitted_spin_bound'], cfg['max_omitted_spin'])
                self.assertEqual(item['close_neighbors'], [])

    def test_transition_products_at_pinned_starts(self):
        cfg, model, _, rare = inputs()
        spectra, _ = spectra_for(cfg, model, 30)
        starts = np.array([1]+rare)
        for group in RUN['cases'][0]['comparisons']:
            length = group['length']
            parts, direct = [], []
            for det, spec in zip(cfg['detuning_MHz'], spectra, strict=True):
                parts.append(sp.components(spec.f, spec.c, starts, 64, length))
                x = starts[:, None]+np.arange(64*length)/64
                z = real_trace(30, det, x.ravel()).reshape(x.shape)
                direct.append(z.std(axis=1, ddof=1))
            rows = group['examples']
            np.testing.assert_array_equal(starts, [r['start'] for r in rows])
            np.testing.assert_allclose(parts[1]-parts[0], [r['D_B_S'] for r in rows],
                                       atol=1e-8, rtol=0)
            np.testing.assert_allclose(direct[1]-direct[0], [r['difference'] for r in rows],
                                       atol=1e-8, rtol=0)

    def test_center_shift_rankings_and_exception_thresholds(self):
        for case in RUN['cases']:
            short, long = case['comparisons']
            self.assertEqual([short['aligned']['first'], short['aligned']['last']], [19, 3043])
            self.assertEqual([long['aligned']['first'], long['aligned']['last']], [1, 3025])
            self.assertEqual(short['aligned']['counts']['positive'], 981 if case['rate'] == 128 else 980)
            self.assertEqual(long['aligned']['counts']['positive'], 3)
            self.assertEqual(short['ranking'], [0, 1, 2, 3, 4])
            self.assertEqual(long['ranking'], [1, 0, 2, 5, 4])
            for idx, row in enumerate((short, long)):
                data = row['aligned']
                self.assertAlmostEqual(data['share_B']+data['share_S'], 1)
                coeff = [at_center(term, idx, case['rate']) for term in case['terms']]
                self.assertEqual(np.argsort(-np.abs(coeff))[:5].tolist(), row['ranking'])
                self.assertEqual(np.sign(coeff[0]), 1 if idx == 0 else -1)
            x, partial, full, threshold = exceptions(case, RUN['settings']['tie_band_sd'])
            np.testing.assert_array_equal(x, [520, 699, 1486])
            self.assertTrue(np.all((partial < 0) & (full > threshold) & (threshold > 0)))

    def test_multiplicity_and_ranking_ties(self):
        f = np.array([.13, .52, .78])
        c = np.array([.12+.05j, .09j, -.14])
        lines = sp.Spectrum(f, c, np.array([[0, 1], [1, 2], [0, 2]]), 0., 3)
        starts = np.array([0., .14, 1., 7.])
        ranked = sp.leaders([lines, lines], 8, 3, 18)
        self.assertEqual(len(set(ranked)), 18)
        self.assertEqual([entry[0] for entry in ranked], [0, 1]*9)
        total = np.zeros((len(starts), 2))
        for _, kind, i, j in ranked[::2]:
            freq, coef = sp.sinusoid(lines, i, j, kind, 8, 3)
            total[:, int(kind == 'sum')] += (coef*np.exp(2j*np.pi*freq*starts)).real
        np.testing.assert_allclose(total, sp.components(f, c, starts, 8, 3)[:, 1:],
                                   atol=1e-13, rtol=0)
        self.assertAlmostEqual(share(-2*starts, starts), -2)
