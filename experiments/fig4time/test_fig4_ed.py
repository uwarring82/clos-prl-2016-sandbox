# SPDX-License-Identifier: MIT
"""Independent finite-box, purity and spectral checks for fig4_ed.py."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fig4_ed as ed
from clos_ed import evolve, hamiltonian as complex_hamiltonian


class SpectralChecks(unittest.TestCase):
    def test_projected_model(self):
        # Synthetic parameters away from the study grid and a signed mode.
        nc, drive, detuning = 3, 0.87, -0.317
        omega = np.array([0.6, 1.15])
        b = np.array([0.6, -0.8])
        eta = 0.48 * b * np.sqrt(omega[0]/omega)
        h = ed.hamiltonian(nc, omega, eta, drive, detuning)
        p = 1j ** np.arange(nc+1)
        phase = np.tile(np.kron(p, p), 2)
        ref = complex_hamiltonian(2, nc, omega, 0.48, drive, detuning, weights=b)
        np.testing.assert_allclose(h, phase[:, None] * ref * phase[None, :].conj(), atol=1e-14)
        nb = [0.35, 1.2]
        weights, _ = ed._thermal_weights(2, nc, nb)
        energy, u = eigh(h)
        obs = ed.observables(energy, u[:len(weights)], weights, drive, (2, 4), (5, 10), 1.5, 1e-10)
        times = (1.5 + np.arange(41)/10) / drive
        z, _ = evolve(2, nc, omega, 0.48, drive, detuning, nb, times, weights=b)
        np.testing.assert_allclose(obs["trace"], z, atol=1e-12, rtol=0)
        self.assertAlmostEqual(obs["windows"][0]["sd"]["5"], z[:21:2].std(ddof=1))
        self.assertAlmostEqual(obs["windows"][1]["sd"]["10"], z.std(ddof=1))
        self.assertAlmostEqual(obs["d_component_inf"], weights @ (1 / (u[:len(weights)]**4).sum(1)))

    def test_degenerate_spectrum_and_matched_window(self):
        # Integer frequencies make [0,1] an exact averaging interval.
        e = np.array([0., 1., 1., 2., 3., 7.])
        u = np.linalg.qr(np.random.default_rng(42).standard_normal((6, 6)))[0]
        up = u[:3]
        w = np.array([.50, .33, .17])
        obs = ed.observables(e, up, w, 2., (1, 2), (10, 20), 1., 1e-10)
        self.assertEqual(obs["energy_groups"], 5)
        self.assertEqual(obs["gap_groups"], 7)
        # Uniform quadrature integrates all harmonics through 14 exactly.
        signals = []
        for t in np.arange(32)/32:
            psi = (u * np.exp(-2j*np.pi*e*t)) @ up.T
            signals.append(w @ (2*(abs(psi[:3])**2).sum(0)-1))
        self.assertAlmostEqual(obs["sd_inf"], np.std(signals), places=13)
        self.assertAlmostEqual(obs["d_component_inf"], obs["windows"][1]["d_component"])
        self.assertAlmostEqual(obs["d_mixed_inf"], obs["windows"][1]["d_mixed"])
        # Average the full state over [1,2] in periods using Gauss quadrature.
        nodes, weights = np.polynomial.legendre.leggauss(48)
        average = np.zeros((3, 6, 6), complex)
        for t, wt in zip((nodes+3)/4, weights/2, strict=True):
            psi = ((u * np.exp(-2j*np.pi*e*t)) @ up.T).T
            average += wt * psi[:, :, None] * psi[:, None, :].conj()
        mixed = np.einsum("a,aij->ij", w, average)
        comp = w @ (1 / (abs(average)**2).sum((1, 2)))
        self.assertAlmostEqual(obs["windows"][0]["d_component"], comp, places=12)
        self.assertAlmostEqual(obs["windows"][0]["d_mixed"], 1/(abs(mixed)**2).sum(), places=12)
        self.assertLess(comp, obs["d_component_inf"])
        self.assertLess(obs["windows"][0]["d_mixed"], obs["d_mixed_inf"])
        # Check that arbitrary orthogonal choices inside a degenerate pair
        # leave the energy-projector result invariant.
        rotated = up.copy()
        rotated[:, 1:3] = up[:, 1:3] @ np.array([[.6, .8], [-.8, .6]])
        second = ed.observables(e, rotated, w, 2., (1,), (10,), 1., 1e-10)
        for key in ("sd_inf", "d_component_inf", "d_mixed_inf"):
            self.assertAlmostEqual(obs[key], second[key], places=13)

    def test_tolerance_and_static_limit(self):
        e = np.array([0., 4e-11, 1., 1.+4e-11])
        p = np.array([.75, .25])
        obs = ed.observables(e, np.eye(4)[:2], p, 1., (1,), (10,), 0., 1e-10)
        self.assertEqual(obs["energy_groups"], 2)
        self.assertEqual(obs["energy_groups_fine"], 4)
        self.assertEqual(obs["sd_inf"], 0)
        self.assertAlmostEqual(obs["d_component_inf"], 1.)
        self.assertAlmostEqual(obs["d_mixed_inf"], 1/(p @ p))
        self.assertEqual(ed._gap_sd(np.empty(0), np.empty(0), 1e-10), (0., 0))
        self.assertEqual(ed._gap_sd(np.array([1., 1.]), np.array([1., -1.]), 1e-10), (0., 1))


class ArchiveChecks(unittest.TestCase):
    def test_zero_detuning(self):
        directory = ed.ROOT / "bench/spin/reference"
        for n, filename in ((1, "stage0.json"), (2, "n2.json")):
            ref = json.loads((directory / filename).read_text())
            result = ed.solve(n, 22, 0., lengths=(13,), rates=(10,), start=0.)
            np.testing.assert_allclose(result["trace"], ref["zero"], atol=5e-11, rtol=0)
            json.dumps(result, allow_nan=False)


if __name__ == "__main__":
    unittest.main()
