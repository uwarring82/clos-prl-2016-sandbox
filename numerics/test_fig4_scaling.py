# SPDX-License-Identifier: MIT
"""Offline checks for the Figure 4 coordinate and July sensitivity records."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'experiments'))
from fig4_population import inverse_radii
from fig4_scaling import analyze, exponent, inputs, POPULATION, SELECTION


def record(name):
    result = json.loads((ROOT/'results/scaling'/f'{name}.json').read_text())
    stem = 'fig4_scaling' if name == 'fig4' else 'fig4_july'
    script = ROOT/'experiments'/f'{stem}.py'
    if result['script_sha256'] != sha256(script.read_bytes()).hexdigest():
        raise ValueError('Different source script')
    return result


class ScalingChecks(unittest.TestCase):
    def test_slopes(self):
        # Independent check with two different group amplitudes.
        d = np.array([2., 4., 16., 32.])
        z = np.array([1., 1., 2., 2.])/np.sqrt(d)
        n = np.array([1, 1, 2, 2])
        self.assertAlmostEqual(exponent(d, z, groups=n), .5)
        self.assertNotAlmostEqual(exponent(d, z), .5)
        indices = [0, 0, 1, 2, 3]
        self.assertAlmostEqual(exponent(d[indices], z[indices], weights=np.array([.5, .5, 1, 1, 1])),
                               exponent(d, z))

    def test_marker_assignment(self):
        report = record('fig4')
        self.assertEqual(report['population_sha256_lf'], POPULATION)
        self.assertEqual(report['selection_sha256_lf'], SELECTION)
        self.assertEqual(report['guide']['knots'], 101)
        self.assertLess(report['guide']['max_vertical_error'], 5.3e-5)
        rows = report['observations']
        self.assertEqual(len({r['path'] for r in rows}), 58)
        self.assertEqual([(r['N'], r['MHz']) for r in rows if not r['strict']], [(3, 1.2), (4, 1.6)])
        for group, mask in zip(*inputs(), strict=True):
            obs = [r for r in rows if r['N'] == group['N']]
            self.assertEqual(len(obs), mask['fig4'])
            for r in obs:
                item, = (x for x in group['rows'] if abs(r['pdf_D']-x[3]) < .0003)
                self.assertEqual((r['MHz'], r['archive'], r['archive_width']),
                                 (item[0], item[3], item[4]))
                self.assertAlmostEqual(r['all_thermal'], item[3]+item[9])
                self.assertAlmostEqual(r['all_root'], item[3]+item[5])
                if r['N'] == 5:
                    self.assertAlmostEqual(r['thermal_width'], item[4]+item[10])
                    self.assertLess(r['thermal'], r['archive'])
                else:
                    self.assertEqual(r['thermal'], r['archive'])

    def test_statistics(self):
        report = record('fig4')
        rows = report['observations']
        result = analyze(rows)
        self.assertEqual(result['settings'], 45)
        for key in ['archive', 'thermal']:
            for sample in ['fixed_low', 'own_low']:
                stats = result[key][sample]
                self.assertAlmostEqual(stats['exponent'], report['statistics'][key][sample]['exponent'])
                select = key if sample == 'own_low' else 'archive'
                subset = [r for r in rows if r[select] <= 25]
                x, y = np.log([[r[key], r['delta']] for r in subset]).T
                # One dummy intercept per ion count gives the common within-group slope.
                groups = np.eye(5)[[r['N']-1 for r in subset]]
                fit = np.linalg.lstsq(np.column_stack((x, groups)), y, rcond=None)[0]
                self.assertAlmostEqual(stats['within_N_exponent'], -fit[0])
                self.assertAlmostEqual(stats['exponent'], -np.polyfit(x, y, 1)[0])
                w = stats['within_N_logD_variance_fraction']
                self.assertTrue(.08 < w < .083)
                mixed = w*stats['within_N_exponent']+(1-w)*stats['between_N_exponent']
                self.assertAlmostEqual(mixed, stats['exponent'])
        self.assertAlmostEqual(result['archive']['own_low']['exponent'], .533244, places=6)
        self.assertAlmostEqual(result['thermal']['fixed_low']['exponent'], .547642, places=6)
        self.assertAlmostEqual(result['thermal']['own_low']['exponent'], .518775, places=6)
        self.assertEqual(result['archive']['span_cut_paths'], result['crossing_paths'])
        self.assertEqual([r['MHz'] for r in rows if r['path'] in result['crossing_paths']], [.2, 1.6])
        for key, count, full in [('archive', 7, 5), ('thermal', 5, 3)]:
            high = result[key]['own_high']
            self.assertEqual(high['ions'], [5])
            self.assertEqual(high['symbols'], count)
            self.assertEqual(high['above'], count)
            self.assertEqual(result[key]['above_with_full_bar'], full)
        self.assertGreater(result['thermal']['own_high']['min_corner_excess'], .0099)

    def test_paired_sweeps(self):
        july = record('july')
        self.assertEqual(july['population_sha256_lf'], POPULATION)
        shared = 0
        exceptions = []
        for g, ref in zip(july['series'], inputs()[0], strict=True):
            pairs = np.array(g['pairs'])
            freq, u, v, a, up, vp, ap, last_diff = pairs.T
            np.testing.assert_array_equal(np.column_stack((freq, up, vp)), np.array(ref['rows'])[:, :3])
            np.testing.assert_array_equal(ap, 2*np.array(ref['rows'])[:, 4])
            same = (u == up) & (v == vp)
            np.testing.assert_array_equal(same, a == ap)
            self.assertTrue(np.all(last_diff[same] <= g['cutoff']-4))
            shared += int(same.sum())
            for key, mask in [('shared', same), ('changed', ~same)]:
                if not mask.any():
                    continue
                self.assertEqual(g[key]['count'], int(mask.sum()))
                for day, b, e, shift in [('july04', u, v, a), ('july17', up, vp, ap)]:
                    f = ref['factor']
                    _, rs, rc = inverse_radii(b, e, e+shift, shift/2, f)
                    trial = f*(e-b)
                    for model, pred, rad in [('secant', trial, rs),
                                             ('constrained', np.maximum(trial, (b-e)/4), rc)]:
                        scores = g[key][day][model]
                        self.assertEqual(scores['direct'], int(sum(abs(pred[mask]-shift[mask]) <= 1e-6)))
                        self.assertEqual(scores['compatible'], int(sum(rad[mask] <= .0005+1e-10)))
                        if model == 'constrained' and day == 'july04':
                            exceptions.extend((g['N'], w) for w in freq[mask & (rad > .0005+1e-10)])
        self.assertEqual(shared, 52)
        self.assertEqual(exceptions, [(1, 1.8), (2, .7)])

    def test_scaling_note(self):
        subprocess.run([sys.executable, '-I', 'tools/verify_notes.py', '2026-12-18-scaling'],
                       cwd=ROOT, check=True)
