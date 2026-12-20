# SPDX-License-Identifier: MIT
"""Synthetic tests only. No Table III evolutions."""

import sys
from pathlib import Path
import unittest
from unittest.mock import patch
import json

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reference as ref
import run
import score


class Relaxation(unittest.TestCase):
    def test_stationary(self):
        # Continuous shifts over one common period, including an exact alias.
        g = np.array([0.125, 0.375, 20.0, 20.125])
        a = np.array([0.17, 0.03j, 0.11, -0.07])
        t = np.arange(81) / 20
        shifted = np.arange(1024)[:, None] * 8 / 1024 + t
        z = 0.15 + 2 * sum((v * np.exp(2j * np.pi * f * shifted)).real for v, f in zip(a, g))
        self.assertAlmostEqual(ref.stationary(g, a, 1.0, 20), z.var(axis=1, ddof=1).mean())
        self.assertAlmostEqual(ref.stationary(g[2:3], a[2:3], 1.0, 20), 0.0)

    def test_coherent_groups(self):
        e = np.array([0.0, 0.0, 1.0, 2.0])
        c = np.zeros((4, 4))
        c[2, 0] = 0.1
        c[2, 1] = 0.2
        c[3, 2] = -0.3
        c[1, 0] = 0.07
        c += c.T.copy()
        for v in run.limits(e, c, np.eye(4) / 4, 1.0).values():
            self.assertAlmostEqual(v["mean"], 0.14)
            self.assertAlmostEqual(v["sd"], 0.0)
            self.assertAlmostEqual(v["var4"]["20"], 0.0)
            self.assertEqual(v["levels"], 3)

    def test_signal(self):
        # Exactly solvable spin, unequal retention and arbitrary frequency.
        e = np.array([-0.15, 0.15])
        up = np.array([[1.0, 1.0]]) / np.sqrt(2)
        r = run.evaluate(e, up, np.array([0.7]), 1.0)
        t = 1 + np.arange(1921) / 40
        np.testing.assert_allclose(r["trace"], 0.7 * np.cos(2 * np.pi * 0.3 * t), atol=1e-12)
        self.assertAlmostEqual(r["limits"]["central"]["sd"], 0.7 / np.sqrt(2))
        self.assertAlmostEqual(r["Q"]["12"], 0.7**2 * (1 + np.sinc(0.3 * 12) ** 2) / 2)
        summary = score.reduce_box(r, 20, "central")
        self.assertEqual(len(summary["local"]), 12)
        for a, s in summary["local"].items():
            group = np.asarray(r["trace"])[(int(a) - 1) * 40 : (int(a) + 3) * 40 + 1 : 2]
            self.assertEqual(len(group), 81)
            self.assertAlmostEqual(s["sd"], group.std(ddof=1))
            self.assertAlmostEqual(
                s["rms_about_inf"] ** 2, (80 / 81) * s["sd"] ** 2 + s["mean_offset"] ** 2
            )

    def test_all_cases_on_toy_traces(self):
        # Mock the input loader with one known waveform scaled by count.
        # No ion Hamiltonian, population grid or study records are touched.
        e = np.array([-0.235, 0.235])
        up = np.array([[1.0, 1.0]]) / np.sqrt(2)
        fake = {}
        for n in run.CUTS:
            box = run.evaluate(e, up, np.array([0.9 / n]), 1.0)
            fake[n] = {d: {k: box for k in ("low", "bridge", "high")} for d in run.KHZ}
        with patch.object(score, "load", return_value=(fake, {})):
            out = score.score(None)
        json.dumps(out, allow_nan=False)
        self.assertFalse(out["sensitive"])
        for case in out["cases"].values():
            for fit in case["descriptive_exponents"].values():
                self.assertAlmostEqual(fit["infinite"], 0.5)
                for k in ("local", "spans12"):
                    for value in fit[k].values():
                        self.assertAlmostEqual(value, 0.5)

    def test_criterion(self):
        def check(anchor, late, last):
            rows = {
                d: dict(
                    Q12_excess=0.001,
                    local={
                        str(a): dict(over_stationary=anchor if a < 21 else last if a == 45 else x)
                        for a in ref.STARTS
                    },
                )
                for d, x in zip(run.KHZ, late, strict=True)
            }
            return score.assess(rows)

        self.assertTrue(check(1.5, [1.1] * 5, 1.1)["sustained"])
        self.assertFalse(check(1.5, [1.1] * 5, 1.6)["sustained"])
        self.assertFalse(check(1.1, [1.0] * 5, 1.0)["continued_decline"])
        self.assertFalse(check(1.5, [0.3] * 5, 1.0)["continued_decline"])
        self.assertFalse(check(1.5, [1.0] * 3 + [1.6] * 2, 1.0)["continued_decline"])
        with self.assertRaises(ValueError):
            score.assess({})


if __name__ == "__main__":
    unittest.main()
