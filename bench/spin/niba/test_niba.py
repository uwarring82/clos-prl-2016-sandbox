# SPDX-License-Identifier: MIT
"""Independent convention and integration tests. Run with python -I test_niba.py."""
import importlib.util
import json
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("niba_solver", HERE / "run.py")
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)

import numpy as np  # noqa: E402
from scipy.linalg import expm  # noqa: E402


def harmonic_check(delta):
    """Independent post-run check, a finite Fock sum and a matrix exponential.

    Each harmonic k=m-n of the forward kernel contains thermal transition
    weight w[k]. The backward kernel has weight w[-k] at the same frequency.
    The variables c and d store the cosine and sine convolutions of s*z+a.
    """
    n = np.arange(60)
    a = np.diag(np.sqrt(n[1:]), 1)
    d = expm(1j * run.ETA * (a + a.T))
    p = (run.NBAR / (1 + run.NBAR))**n
    weights = abs(d)**2 * (p / p.sum())[:, None]
    k = np.arange(1 - len(n), len(n))
    w = np.array([np.trace(weights, offset=int(m)) for m in k])
    b = 2 * np.pi * (delta - k * run.MODE) / run.DRIVE
    s = 2 * np.pi**2 * (w + w[::-1])
    asym = 2 * np.pi**2 * (w - w[::-1])
    # State order z, constant 1, all cosine channels, all sine channels.
    y = np.zeros(2 + 2 * len(k))
    y[:2] = 1
    matrix = np.zeros((y.size, y.size))
    cosines = slice(2, 2 + len(k))
    sines = slice(2 + len(k), None)
    matrix[0, cosines] = -1
    matrix[cosines, 0] = s
    matrix[cosines, 1] = asym
    matrix[cosines, sines] = -np.diag(b)
    matrix[sines, cosines] = np.diag(b)
    step = expm(0.1 * matrix)
    out = [y[0]]
    for _ in range(130):
        y = step @ y
        out.append(y[0])
    return np.array(out)


class Checks(unittest.TestCase):
    def test_direct_single_blip(self):
        # Thermally sum the oscillator matrix elements in the original lab basis.
        # The up state n connects to down m with energy gap delta + (n-m) omega.
        n = np.arange(60)
        a = np.diag(np.sqrt(n[1:]), 1)
        d = expm(1j * run.ETA * (a + a.T))
        p = (run.NBAR / (1 + run.NBAR))**n
        weights = abs(d)**2 * (p / p.sum())[:, None]
        lags = np.array([0, 0.019, 0.24, 0.51, 0.97, 2.45, 5.2, 13.0])
        for delta in run.DETUNINGS.values():
            symmetric, asymmetric = run.kernels(lags, delta)
            for sgn in (-1, 1):
                gap = sgn * delta + run.MODE * np.subtract.outer(n, n)
                exact = [np.sum(weights * np.cos(2 * np.pi * gap * u / run.DRIVE))
                         for u in lags]
                np.testing.assert_allclose((symmetric + sgn * asymmetric) / run.TAU**2,
                                           exact, atol=1e-12, rtol=0)

    def test_uncoupled_rabi(self):
        for delta in run.DETUNINGS.values():
            x, z = run.solve(3.0, delta, 2000, 4, eta=0.0)
            r = (delta / run.DRIVE)**2
            exact = (r + np.cos(2 * np.pi * np.sqrt(1 + r) * x)) / (1 + r)
            np.testing.assert_allclose(z, exact, atol=1e-5, rtol=0)

    def test_harmonic_check(self):
        # Added after scoring to diagnose the unphysical signed trace.
        scores = json.loads((HERE / "trace.json").read_text())
        for key, delta in run.DETUNINGS.items():
            direct = harmonic_check(delta)
            np.testing.assert_allclose(scores[key], direct, atol=2e-5, rtol=0)
            if delta > 0:
                self.assertLess(float(direct.min()), -1.7)

    def test_records(self):
        scores = json.loads((HERE / "trace.json").read_text())
        summary = json.loads((HERE / "records/summary.json").read_text())
        frozen = json.loads((HERE / "records" / summary["final_run"]).read_text())
        self.assertEqual(scores, frozen["traces"])
        self.assertTrue(summary["self_converged"])
        self.assertFalse(summary["passed"])
        ref = run.read_grid()
        for key in run.DETUNINGS:
            residual = np.subtract(scores[key], ref[key])
            reported = summary["common_grid_vs_ED"][key]
            self.assertAlmostEqual(max(abs(residual)), reported["max_abs"])
            self.assertAlmostEqual(np.mean(residual**2)**0.5, reported["rms"])
        for key in run.NATIVE:
            self.assertEqual(len(scores[key]), len(ref[key + "_x"]))

    def test_no_extrapolation(self):
        for invalid in (-0.05145, 1.1):
            with self.assertRaises(ValueError):
                run.sample([0, 1], [1, 0], [invalid])


if __name__ == "__main__":
    unittest.main()
