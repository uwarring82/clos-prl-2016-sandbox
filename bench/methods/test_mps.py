# SPDX-License-Identifier: MIT
"""Fast, independent checks of compression, sign, gauge and time order."""
from functools import reduce
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from mps import Diagnostics, _add, evolve, thermal_local  # noqa: E402
from clos_ed import _projected_displacement, evolve as dense  # noqa: E402


def unpack(cores):
    state = cores[0]
    for v in cores[1:]:
        state = np.tensordot(state, v, axes=(-1, 0))
    return state.ravel()


class MPS(unittest.TestCase):
    def test_rounding(self):
        rng = np.random.default_rng(42)

        def train(ranks):
            result = []
            for l, d, r in zip(ranks, (2, 4, 3, 2), ranks[1:]):
                x = rng.normal(size=(l, d, r)) + 1j*rng.normal(size=(l, d, r))
                result.append(x / np.linalg.norm(x))
            return result
        a, b = train([1, 3, 5, 2, 1]), train([1, 2, 4, 2, 1])
        target = unpack(a) + 2j*unpack(b)
        for cap in (2, 12):
            stats = Diagnostics()
            result = _add(a, b, 2j, cap, 1e-12, stats)
            err2 = np.linalg.norm(unpack(result) - target)**2
            self.assertAlmostEqual(stats.discarded_sum, err2, places=12)
            self.assertAlmostEqual(np.linalg.norm(unpack(result)), np.linalg.norm(result[-1]))
            self.assertLessEqual(stats.peak_bond, cap)
            if cap == 2:
                self.assertGreater(stats.cap_hits, 0)
                self.assertGreater(err2, 1e-6)
            else:
                self.assertLess(err2, 1e-20)

    def test_thermal_vs_dense(self):
        # The dense solver is in the complex Fock gauge, with no ancillas.
        w, nb, Om = np.array([.704, 1.231]), [.6, 1.1], 1.42
        times = np.arange(21)*.05
        eta = .54*np.sqrt(w[0]/w)
        local = thermal_local(nb, [3, 3])
        for wz in (-1.25, 0., 1.25):
            target, _ = dense(2, 3, w, .54, Om, wz, nb, times)
            errors = []
            for steps in (1, 2, 4):
                z, norm, _ = evolve(w, eta, Om, local, times, wz=wz,
                                    cap=32, substeps=steps, tol=0.)
                errors.append(float(abs(z-target).max()))
            self.assertLess(errors[-1], 5e-6)
            self.assertLess(abs(norm-1).max(), 5e-6)
            self.assertTrue(all(12 < a/b < 20 for a, b in zip(errors, errors[1:])), errors)

    def test_unequal_pure_modes(self):
        # A complex state exercises the actual phases of D, not just |D_mn|.
        w, eta, q = [.72, 1.16, 1.68], [.33, -.47, .12], [2, 4, 3]
        rng = np.random.default_rng(17)
        local = []
        for d in q:
            v = rng.normal(size=d) + 1j*rng.normal(size=d)
            local.append(v/np.linalg.norm(v))
        D = reduce(np.kron, [_projected_displacement(d-1, e) for d, e in zip(q, eta)])
        E = np.diag(w @ np.indices(q).reshape(len(q), -1))
        H = np.block([[E, .55*D], [.55*D.conj().T, E]])
        energy, V = eigh(H)
        c = V[:len(E)].conj().T @ reduce(np.kron, local)
        times = np.array([0., .05, .11, .11, .18, .24, .33])
        up = V[:len(E)] @ (c[:, None] * np.exp(-2j*np.pi*np.outer(energy, times)))
        exact = 2*np.sum(abs(up)**2, axis=0) - 1
        real_basis = [(v * 1j**np.arange(len(v)))[:, None] for v in local]
        z, norm, _ = evolve(w, eta, 1.10, real_basis, times, substeps=6)
        np.testing.assert_allclose(z, exact, atol=1e-6, rtol=0)
        np.testing.assert_allclose(norm, 1, atol=1e-6, rtol=0)

    def test_limits(self):
        local = thermal_local([0.8], [4])
        times = np.arange(31)/40
        z, norm, _ = evolve([.7], [0.], 1., local, times)
        np.testing.assert_allclose(z, np.cos(2*np.pi*times), atol=1e-6, rtol=0)
        z, norm, _ = evolve([.7], [.54], 0., local, times)
        np.testing.assert_allclose(z, 1., atol=1e-12, rtol=0)
        with self.assertRaises(ValueError):
            thermal_local([.8], [-1])
        with self.assertRaises(ValueError):
            evolve([.7], [.54], 1., local, [1., 0.])
        with self.assertRaises(ValueError):
            evolve([.7], [.54], 1., local, [0.], cap=0)


if __name__ == "__main__":
    unittest.main()
