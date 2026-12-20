# SPDX-License-Identifier: MIT
"""Independent four-ion validation using the original complex Hamiltonian.

The finite checks use matrix exponentials and Gauss–Legendre quadrature
in the Fock basis, with no eigensolver or spectral integration kernel.
"""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh, expm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE), str(ROOT / "numerics")]
from chain import modes
from clos_ed import hamiltonian
from return_ed import dimensions, solve
from study import compare as cutoff_change

LENGTHS = (6, 12, 24)
DRIVE = 1.37
DETUNING = 1.20
ATOL = 1e-10


def quadrature(h, weights, order=40):
    """Integrate ρ(t) over [1,1+T] and return probabilities over lags [0,T]."""
    k = len(weights)
    gen = -2j * np.pi * h / DRIVE
    step = expm(gen)
    nodes, q = np.polynomial.legendre.leggauss(order)
    nodes, q = (nodes + 1) / 2, q / 2
    # Propagate one column per initial spin-up Fock component.
    psi = np.array([expm(gen * x)[:, :k] for x in nodes])
    densities = np.zeros((k, 2*k, 2*k), complex)
    zero = np.zeros((k, k))
    first = np.zeros_like(zero)
    for period in range(max(LENGTHS)):
        # Entries are probabilities of returning to any spin-up Fock state.
        transitions = abs(psi[:, :k])**2
        zero += np.einsum("l,lij->ij", q, transitions)
        first += np.einsum("l,lij->ij", q * (period + nodes), transitions)
        psi = step @ psi
        states = psi.transpose(2, 1, 0)
        densities += (states * q) @ states.conj().transpose(0, 2, 1)
        t = period + 1
        if t in LENGTHS:
            average = densities / t
            mixture = np.einsum("i,ijk->jk", weights, average)
            direct = [weights @ (1 / (abs(average)**2).sum((1, 2))),
                      1 / (abs(mixture)**2).sum()]
            integral = 2 * (zero - first/t) / t
            lag = [weights @ (1 / integral.diagonal()), 1 / (weights @ integral @ weights)]
            yield t, direct, lag, integral


def compare(cell, expected):
    np.testing.assert_allclose([cell["component"], cell["mixed"]], expected, atol=ATOL, rtol=0)


class ReturnChecks(unittest.TestCase):
    def test_four_ions(self):
        # A two-level box in every mode retains cross-component transitions.
        ratios, amplitudes = modes(4)
        h = hamiltonian(4, 1, 0.708 * ratios, 0.54, DRIVE, DETUNING, weights=amplitudes)
        energy, u = eigh(h, driver="evr")
        self.assertGreater(np.diff(energy).min(), 1e-9)
        occupations = np.indices((2,)*4).reshape(4, -1)
        means = np.array([0.7, 1., 1., 1.])[:, None]
        w = np.prod((means/(1+means))**occupations, axis=0)
        record = solve(1, DETUNING)
        native = w / w.sum()
        expected = []
        sample = [0, 1, 13, 60, 120, 239, 240]
        for j in sample:
            propagator = expm((-2j * np.pi * j / (10 * DRIVE)) * h)
            p = abs(propagator[:len(w), :len(w)])**2
            expected.append([native @ p.diagonal(), native @ p @ native])
        curves = np.array([record["returns"][kind] for kind in ("component", "mixed")])
        self.assertEqual(curves.shape, (2, 241))
        np.testing.assert_allclose(curves[:, sample].T, expected, rtol=0, atol=ATOL)

        # The lower cutoff is zero. Only the vacuum is populated initially,
        # but evolution still explores the full cutoff-one Hamiltonian.
        vacuum = np.zeros_like(w)
        vacuum[0] = 1
        for tag, weights in (("native", native), ("restricted", vacuum)):
            result = record[tag]
            for t, direct, lag, integral in quadrature(h, weights):
                with self.subTest(tag=tag, periods=t):
                    compare(result[str(t)], direct)
                    compare(result[str(t)], lag)
                    if tag == "native":
                        # Using only self-returns in the mixture would fail here.
                        diagonal_only = 1 / (weights**2 @ integral.diagonal())
                        self.assertGreater(diagonal_only - direct[1], 1)
            # Distinct energies imply an infinite-time mean diagonal in energy.
            p = abs(u[:len(weights)])**2
            limit = [weights @ (1 / (p**2).sum(axis=1)), 1 / ((weights @ p)**2).sum()]
            for key in ("inf", "inf_fine", "inf_coarse"):
                compare(result[key], limit)

    def test_embedded_support(self):
        # The old box is a tensor slice, not the first 16 entries.
        ratios, amplitudes = modes(4)
        h = hamiltonian(4, 2, 0.708 * ratios, .54, DRIVE, DETUNING, weights=amplitudes)
        energy, u = eigh(h, driver="evr")
        self.assertGreater(np.diff(energy).min(), 1e-9)
        occ = np.indices((3,)*4).reshape(4, -1)
        means = np.array([.7, 1., 1., 1.])[:, None]
        w = np.prod((means/(1+means))**occ, axis=0)
        w[occ.max(axis=0) > 1] = 0
        w /= w.sum()
        p = abs(u[:len(w)])**2
        expected = [w @ (1 / (p**2).sum(axis=1)), 1 / ((w @ p)**2).sum()]
        compare(solve(2, DETUNING)["restricted"]["inf"], expected)

    def test_both_increments_required(self):
        def box(value):
            return dict(native={"12": {"component": value}},
                        restricted={"12": {"component": 198.5}}, retained=1.)
        for before in (False, True):
            hit = cutoff_change(0., 8, "12", "component", box(199.), box(200.), before)
            self.assertTrue(hit["pass"])
            self.assertEqual(hit["stable"], before)
            self.assertAlmostEqual(hit["evolution"] + hit["ensemble"], hit["change"])
            miss = cutoff_change(0., 8, "12", "component", box(201.001), box(200.), before)
            self.assertFalse(miss["pass"])
            self.assertFalse(miss["stable"])

    def test_degenerate_spectrum(self):
        # All windows contain whole periods. A discrete period average on 16
        # phases exactly removes nonzero integer gaps no larger than 9 MHz.
        energy = np.array([0., 0., 1., 1., 1., 3., 7., 9.])
        u = np.linalg.qr(np.random.default_rng(42).standard_normal((8, 8)))[0]
        w = np.array([0.55, 0.25, 0.15, 0.05])
        averaged = np.zeros((4, 8, 8), complex)
        for k in range(16):
            psi = ((u * np.exp(-2j*np.pi*energy*k/16)) @ u[:4].T).T
            averaged += psi[:, :, None] * psi[:, None, :].conj() / 16
        mixture = np.einsum("i,ijk->jk", w, averaged)
        expected = [w @ (1 / (abs(averaged)**2).sum((1, 2))), 1 / (abs(mixture)**2).sum()]
        rotated = u.copy()
        rotated[:, :2] = u[:, :2] @ np.array([[.6, .8], [-.8, .6]])
        # Force a repeated level across a block boundary.
        for up in (u[:4], rotated[:4]):
            result = dimensions(energy, up, w, 1., block=3)
            for key in ("6", "12", "24", "inf", "inf_fine", "inf_coarse"):
                with self.subTest(duration=key):
                    compare(result[key], expected)


if __name__ == "__main__":
    unittest.main()
