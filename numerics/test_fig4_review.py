# SPDX-License-Identifier: MIT
"""Offline checks for the independent Fig. 4 review, including the new fits."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from fig4_review import classify, fit, fraction, sensitivity

REVIEW = json.loads((ROOT/'results/review/fig4.json').read_text())
ORIGINAL = json.loads((ROOT/'results/scaling/fig4.json').read_text())


class ReviewChecks(unittest.TestCase):
    def test_population(self):
        a = REVIEW['population']
        pop = json.loads((ROOT/'results/population/fig4.json').read_text())
        self.assertEqual(a['compatible_signed_constrained'], [77, 80])
        self.assertEqual([r[:2] for r in a['incompatible']], [[1, 1.8], [2, .7]])
        self.assertEqual((a['shared_pairs'], a['changed_offsets']), (52, 30))
        self.assertEqual(a['common_suffix_range'], [4, 12])
        self.assertLess(a['max_center_minus_twice_width_minus_last'], 4e-15)
        counts = {key: np.zeros(4, dtype=int) for key in ('tied', 'unequal')}
        for g in pop['series']:
            factors = []
            for root in (True, False):
                p, q = (fraction(g['nbar'], g['cutoff']-i, root) for i in (1, 0))
                if root:
                    self.assertLess(abs(q-g['observed']), 1.7e-10)
                factors.append((1-q)/(2*(q-p)))
            for row in g['rows']:
                _, u, v, center, width = row[:5]
                hits, rs, rc = classify(u, v, center, width, *factors)
                np.testing.assert_allclose([rs, rc], row[-2:], atol=2e-8, rtol=0)
                counts['tied' if u == v else 'unequal'] += [1, *hits]
        for name, expected in [('tied', [41, 32, 32, 32]), ('unequal', [41, 33, 36, 0])]:
            self.assertEqual(counts[name].tolist(), expected)
            self.assertEqual([a['direct'][name][k] for k in
                              ('rows', 'signed', 'constrained', 'ordinary')], expected)

    def test_artwork_and_high_points(self):
        a = REVIEW['artwork']
        self.assertEqual([a[k] for k in ('symbols', 'settings', 'strict', 'fig8')], [58, 45, 56, 93])
        self.assertEqual(a['exceptions'], [[3, 1.2], [4, 1.6]])
        self.assertLess(a['max_D_error'], .00018)
        self.assertGreater(a['min_alternative_error'], .0099)
        self.assertLess(a['max_width_error'], .00011)
        self.assertEqual(a['guide']['vertices'], 101)
        self.assertAlmostEqual(a['guide']['median'], .370, places=5)
        self.assertLess(a['guide']['max_residual'], .000053)
        high = REVIEW['regressions']['high']
        self.assertEqual([r['N'] for r in high], [5]*7)
        self.assertEqual([r['MHz'] for r in high if r['D'] <= 25], [.2, 1.6])
        self.assertEqual([r['MHz'] for r in high if r['low'] > 25], [.6, .9, 1.2])
        self.assertEqual([r['MHz'] for r in high if r['archive_low'] <= 25], [.2, 1.6])
        self.assertGreater(min(r['corner'] for r in high if r['D'] > 25), .0099)

    def test_fits_against_archived_statistics(self):
        rows = [dict(zip(REVIEW['fit_columns'], row, strict=True)) for row in REVIEW['fit_rows']]
        baseline = sensitivity(ORIGINAL['observations'])
        self.assertLess(REVIEW['max_extraction_effect'], .00002)
        for key, coord, selection in [('archive', 'archive', 'fixed_low'),
                                      ('thermal_fixed', 'thermal', 'fixed_low'),
                                      ('thermal_resplit', 'thermal', 'own_low')]:
            ref = ORIGINAL['statistics'][coord][selection]
            subset = [r for r in rows if r[coord if selection == 'own_low' else 'archive'] <= 25]
            replay = fit(subset, coord)
            for k, field in [('pooled', 'exponent'), ('within', 'within_N_exponent'),
                             ('equal_pooled', 'equal_setting_exponent'),
                             ('fraction_within', 'within_N_logD_variance_fraction')]:
                self.assertAlmostEqual(baseline[key][k], ref[field], places=11)
                self.assertAlmostEqual(replay[k], ref[field], delta=2e-5)
                self.assertAlmostEqual(replay[k], REVIEW['regressions'][key][k])
            groups = replay['groups'].values()
            self.assertAlmostEqual(sum(g['share']*g['slope'] for g in groups), replay['within'])
            # Collapse repeated settings to log means. This checks inverse-count weighting.
            settings = {}
            for r in subset:
                settings.setdefault((r['N'], r['MHz']), []).append(r)
            unique = [dict(g[0], delta=np.exp(np.mean(np.log([r['delta'] for r in g]))))
                      for g in settings.values()]
            p = fit(unique, coord)['within']
            self.assertAlmostEqual(p, replay['equal_within'])
            self.assertAlmostEqual(p, REVIEW['regressions'][key]['equal_within'])
        g = REVIEW['regressions']['archive']
        self.assertAlmostEqual(g['equal_within'], .170832, places=6)
        self.assertAlmostEqual(g['groups']['4']['share'], .639662, places=6)
        self.assertEqual(g['groups']['5']['settings'], 2)

    def test_signed_review(self):
        self.assertEqual(REVIEW['script_sha256'],
                         sha256((ROOT/'experiments/fig4_review.py').read_bytes()).hexdigest())
        subprocess.run([sys.executable, '-I', 'tools/verify_notes.py', '2026-12-18-review'],
                       cwd=ROOT, check=True)
