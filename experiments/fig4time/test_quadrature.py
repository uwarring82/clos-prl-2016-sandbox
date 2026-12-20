# SPDX-License-Identifier: MIT
"""Cross-check one archived Fig. 4(b) run using the pinned complex Hamiltonian.

Use explicit state propagation and composite Gauss–Legendre integration for
both finite dimensions. This check is independent of the study's sinc kernel.
"""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "numerics"))
from clos_ed import hamiltonian

RECORD = ROOT / "results/fig4time/runs/n1_det0.30_nc20.json"
LENGTHS = (6, 12, 24)
DRIVE = 0.73
ATOL = 1e-10


class QuadratureChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.row = json.loads(RECORD.read_text())["result"]
        h = hamiltonian(1, 20, [0.724], 0.54, DRIVE, 0.30)
        cls.energy, cls.u = eigh(h, driver="evr")
        cls.initial = cls.u[:21].conj().T
        cls.w = (0.8 / 1.8) ** np.arange(21)
        cls.w /= cls.w.sum()

    def psi(self, t):
        """One column per initially spin-up Fock state, t in bare periods."""
        phase = np.exp(-2j * np.pi * self.energy * t / DRIVE)
        return (self.u * phase) @ self.initial

    def test_trace_and_sample_sd(self):
        for key, expected in dict(n=1, nc=20, dimension=42, omega_MHz=[0.724],
                                  drive_MHz=DRIVE, detuning_MHz=0.30, eta=[0.54],
                                  nbar=[0.8], start=1.0, samples_per_period=20).items():
            self.assertEqual(self.row[key], expected, key)
        self.assertAlmostEqual(self.row["retained"], 1 - (0.8 / 1.8)**21, delta=ATOL)
        times = 1 + np.arange(481) / 20
        trace = np.array([self.w @ (2 * (abs(self.psi(t)[:21])**2).sum(0) - 1)
                          for t in times])
        np.testing.assert_allclose(trace, self.row["trace"], rtol=0, atol=ATOL)
        for length, window in zip(LENGTHS, self.row["windows"], strict=True):
            self.assertEqual(window["length"], length)
            for rate in (10, 20):
                sample = trace[:length * 20 + 1:20 // rate]
                self.assertAlmostEqual(sample.std(ddof=1), window["sd"][str(rate)], delta=ATOL)

    def test_direct_and_lag_integrals(self):
        nodes, weights = np.polynomial.legendre.leggauss(64)
        for length, window in zip(LENGTHS, self.row["windows"], strict=True):
            # One 64-node rule per bare period. The same nodes give the lag
            # on [0,T] and the observation time on [1,1+T] after translation.
            tau = (np.arange(length)[:, None] + (nodes + 1) / 2).ravel()
            wt = np.tile(weights, length) / (2 * length)
            states = np.array([self.psi(1 + t) for t in tau])
            amplitudes = np.ascontiguousarray(states.transpose(2, 1, 0))
            average = (amplitudes * wt) @ amplitudes.conj().transpose(0, 2, 1)
            mixed = (self.w[:, None, None] * average).sum(0)
            direct = [self.w @ (1 / (abs(average)**2).sum((1, 2))),
                      1 / (abs(mixed)**2).sum()]

            # The diagonal gives component returns. The mixture also needs
            # transitions between distinct spin-up Fock states.
            transitions = np.array([abs(self.psi(t)[:21])**2 for t in tau])
            integral = np.einsum("k,kij->ij", 2 * (1 - tau / length) * wt, transitions)
            lag = [self.w @ (1 / integral.diagonal()), 1 / (self.w @ integral @ self.w)]
            expected = [window["d_component"], window["d_mixed"]]
            for method, result in (("direct", direct), ("lag", lag)):
                with self.subTest(length=length, method=method):
                    np.testing.assert_allclose(result, expected, rtol=0, atol=ATOL)

    def test_infinite_limits(self):
        # Check that all positive gaps are distinct for this setting before
        # summing the powers of all ordered off-diagonal pairs independently.
        gaps = (self.energy[:, None] - self.energy)[np.tril_indices(len(self.energy), -1)]
        self.assertEqual(self.row["tol_MHz"], 1e-10)
        self.assertGreater(gaps.min(), 1e-9)
        self.assertGreater(np.diff(np.sort(gaps)).min(), 1e-9)
        rho = (self.initial * self.w) @ self.initial.conj().T
        spin = self.u.conj().T @ np.diag(np.repeat([1., -1.], 21)) @ self.u
        power = abs(rho * spin.T)**2
        np.fill_diagonal(power, 0)
        expected = dict(sd_inf=np.sqrt(power.sum()),
                        d_component_inf=self.w @ (1 / (abs(self.initial)**4).sum(0)),
                        d_mixed_inf=1 / (abs(np.diag(rho))**2).sum())
        for suffix in ("", "_fine", "_coarse"):
            self.assertEqual(self.row["energy_groups" + suffix], len(self.energy))
            self.assertEqual(self.row["gap_groups" + suffix], len(gaps))
            for key, value in expected.items():
                self.assertAlmostEqual(self.row[key + suffix], value, delta=ATOL)


if __name__ == "__main__":
    unittest.main()
