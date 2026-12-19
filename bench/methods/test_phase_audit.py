# SPDX-License-Identifier: MIT
"""Lightweight verification of phase recovery, whole-column bootstrap and archive."""
import itertools
import json
from pathlib import Path
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from phase_audit import CASES, RESULTS, analyze, bootstrap, load_case, resample  # noqa: E402
from propagators import SpinModes, evolve_typical  # noqa: E402
from replay_phases import RealFactors, replay  # noqa: E402


class PhaseChecks(unittest.TestCase):
    def test_selected_columns(self):
        for n, seed in CASES:
            source = json.loads((RESULTS / f"n{n}.json").read_text())
            p = source["parameters"]
            r = source["runs"]["typical_converged"]["R"]
            args = (p["omega"], p["eta"], p["Om"], [1, 2, 1, 2, 3][:n])
            times = np.array([0, .1, .2, .4, .5]) / p["Om"]
            expected = evolve_typical(SpinModes(*args), p["nbar"], times, R=r, seed=seed,
                                      grid=[30]*n, return_samples=True)
            indices = [r-1, 1, 0, r//2]
            subset, drift = replay(RealFactors(*args), p["nbar"], times, r, indices, seed)
            np.testing.assert_allclose(subset, expected[:, indices], rtol=0, atol=1e-12)
            self.assertLess(drift, 1e-9)

    def test_whole_columns(self):
        data = np.array([[.2, -.1, .1, .5], [.1, -.3, -.7, .05], [.4, .6, -.2, .7]])
        y = data - data.mean(1, keepdims=True)
        indices = np.array([[0, 0, 1, 3], [3, 2, 2, 2], [1, 1, 2, 3]])
        counts = np.stack([np.bincount(idx, minlength=4) for idx in indices])
        means, se = resample(y, counts)
        expected = np.stack([y[:, idx] for idx in indices])
        np.testing.assert_allclose(means, expected.mean(2), atol=1e-15)
        np.testing.assert_allclose(se, expected.std(2, ddof=1) / 2, atol=1e-15)
        with self.assertRaises(ValueError):
            bootstrap(np.vstack((np.ones(4), y)), np.zeros(4), 77, 5)

    def test_covariance_correction(self):
        y = np.array([[.2, -.3, .1], [.7, -.5, -.2]])
        all_means = np.stack([y[:, idx].mean(1) for idx in itertools.product(range(3), repeat=3)])
        corrected = all_means * np.sqrt(3/2)
        np.testing.assert_allclose(np.cov(corrected.T, ddof=0), np.cov(y, ddof=1) / 3,
                                   rtol=1e-14, atol=1e-16)

    def test_saved_results(self):
        saved = json.loads((RESULTS / "phases" / "audit.json").read_text())
        self.assertEqual([(row["ions"], row["seed"]) for row in saved], CASES)
        for (n, seed), record in zip(CASES, saved):
            times, y, _, z, _ = load_case(n, seed)
            row = analyze(n, seed)
            late = y[times >= 5]
            cov = np.cov(late, ddof=1) / y.shape[1]
            self.assertAlmostEqual(row["late_mean"]["se"]**2, cov.mean(), places=17)
            np.testing.assert_allclose(row["peak"]["delta"], record["peak"]["delta"], atol=1e-13)
            if n == 5:
                self.assertAlmostEqual(times[67], 6.7)
                self.assertAlmostEqual(record["at_6p7"]["delta"], z[67] - y[67].mean())
            for key, metrics in record["bootstrap"]["metrics"].items():
                actual = row["bootstrap"]["metrics"][key]
                self.assertEqual(actual["at_least_observed"], metrics["at_least_observed"])
                for field in ("observed", "q95", "fraction"):
                    np.testing.assert_allclose(actual[field], metrics[field], rtol=1e-10, atol=1e-13)


if __name__ == "__main__":
    unittest.main()
