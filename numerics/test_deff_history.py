# SPDX-License-Identifier: MIT
"""Offline tests for the historical effective-dimension reconstruction."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'experiments'))
from deff_history import dimension, zero


def record(name):
    return json.loads((ROOT / "results/deff" / (name+".json")).read_text())


class TestEffectiveDimension(unittest.TestCase):
    def test_isolated_spin(self):
        # With one motional level, only the detuned spin remains.
        det = np.array([0., .1, .7, 1.8])
        expected = 1/(1-.5*.73**2/(.73**2+det**2))
        np.testing.assert_allclose(dimension(0, det, renormalize=True), expected, atol=1e-12, rtol=0)
        np.testing.assert_allclose(dimension(0, det), expected/1.8, atol=1e-12, rtol=0)

    def test_zero_detuning(self):
        z = zero()
        self.assertAlmostEqual(z["p4"], 2.8572596303, places=8)
        self.assertAlmostEqual(z["exp_same_settings"], 2.9006877792, places=8)
        self.assertAlmostEqual(z["exp_previous_check"], 2.9007272456, places=8)

    def test_signed_sweep(self):
        a = record("replay")
        script = ROOT / "experiments/deff_history.py"
        self.assertEqual(a["script_sha256"], sha256(script.read_bytes()).hexdigest())
        self.assertEqual(sum(r["raw_rows"] for r in a["july17"]), 1415)
        self.assertEqual(sum(r["count"] for r in a["july17"]), 1096)
        for sweep in a["july17"]:
            self.assertEqual(sweep["count"], sweep["within_half_last_digit"])
        f, raw, p4, full, high = np.array(a["one_ion"]["rows"]).T
        self.assertEqual(len(f), 19)
        np.testing.assert_allclose(p4, raw, atol=.0005, rtol=0)
        for expected, nc, order in [(p4, 20, 4), (full, 20, None), (high, 40, None)]:
            np.testing.assert_allclose(dimension(nc, f, order=order), expected, atol=1e-9, rtol=0)
        self.assertGreater(min(abs(full-raw)), .0005)
        self.assertLess(max(abs(high-full)), 5e-7)

    def test_graphical_coverage(self):
        fig = record('figure')
        self.assertEqual(fig['one_ion']['distinct_detunings'], 11)
        self.assertEqual(fig['one_ion']['count'], 13)
        self.assertLess(fig['one_ion']['max_abs'], 1e-4)
        for panel, count in [('fig4', 58), ('fig8', 93)]:
            self.assertEqual(sum(s[panel]['count'] for s in fig['all_ions']), count)
            for s in fig['all_ions']:
                self.assertLess(s[panel]['max_one_sided_width_error'], .0004)
        self.assertEqual(sum(s['sweep']['distinct_detunings'] for s in fig['all_ions']), 82)
        self.assertEqual(len(record('sources')['author_v2']['contents']), 9)

    def test_deff_note(self):
        subprocess.run([sys.executable, "-I", "tools/verify_notes.py", "2026-12-18-deff"],
                       cwd=ROOT, check=True)
