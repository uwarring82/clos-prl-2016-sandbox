"""Regression controls for the December review. Run with OPENBLAS_NUM_THREADS=1."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq
from scipy.special import eval_genlaguerre, gammaln

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from entanglement import log_negativity
from presets import preset
from reference import clos_ed, reduced, transition_groups


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def finite_displacement(nc, eta):
    a = np.diag(np.sqrt(np.arange(1, nc + 1)), 1)
    return expm(1j * eta * (a + a.T))


class ReviewTests(unittest.TestCase):
    def test_artwork_residuals(self):
        # The comparison uses the ED line in the authors' PDF, excluding measured dots.
        artwork = json.loads((HERE / "figure.json").read_text())
        for n, expected in enumerate((0.08470943, 0.15721594, 0.05350341), 1):
            with self.subTest(n=n):
                data = json.loads((HERE / f"preset{n}.json").read_text())
                self.assertEqual(data["config"], preset(n))
                x, z = np.array(artwork[str(n)]).T
                model = np.array([f["z"] for f in data["frames"]])
                reference = np.interp(np.linspace(0, 13, 261), x, z)
                self.assertAlmostEqual(rms(model - reference), expected, delta=1e-8)
                if n == 2:
                    # The two nearly equal projections belong to the simulation.
                    self.assertAlmostEqual(model[60] - model[59], .002063, delta=1e-6)
                    self.assertAlmostEqual(reference[60] - reference[59], .069547, delta=1e-6)

    def test_archive_is_a_different_comparison(self):
        x, archived = np.loadtxt(HERE.parent / "numerics/params/ref/1ion_wz0_num_nc20.dat").T
        p = preset(1)
        baseline, _ = clos_ed.evolve(1, p["nc"], p["omega"], p["eta"][0], p["drive"],
                                     p["det"], p["nbar"], x / p["drive"])
        self.assertEqual(len(x), 201)
        self.assertAlmostEqual(rms(baseline - archived), .09465963, delta=1e-8)

        # Retrospective candidate in PR #2. The historical invocation is unknown.
        n = np.arange(11)
        flip = .735 / 2 * finite_displacement(10, .531030959547895)
        free = np.diag(.724 * n)
        h = np.block([[free, flip], [flip.conj().T, free]])
        weights = (3/7) ** n
        up = np.diag(np.sqrt(weights / weights.sum()))
        replay = [2 * np.linalg.norm(expm(-2j*np.pi*t/.735*h)[:11, :11] @ up)**2 - 1
                  for t in x]
        self.assertLess(rms(replay - archived), 1e-11)

    def test_displacement_convention(self):
        nc, eta = 20, .54
        # Infinite-oscillator matrix elements projected onto levels 0 through nc.
        i, j = np.indices((nc+1, nc+1))
        m, k = np.minimum(i, j), np.abs(i-j)
        exact = (np.exp((gammaln(m+1) - gammaln(m+k+1) - eta**2)/2)
                 * (1j * eta)**k * eval_genlaguerre(m, k, eta**2))
        d = clos_ed._projected_displacement(nc, eta)
        np.testing.assert_allclose(d, exact, atol=1e-12, rtol=0)
        self.assertGreater(np.linalg.norm(d.conj().T @ d - np.eye(nc+1)), .1)
        self.assertGreater(np.linalg.norm(d - finite_displacement(nc, eta)), .1)

    def test_tagged_bell_mixture(self):
        # Separable across (spin, mode 1) | mode 2 by construction. The pairwise
        # and spin-vs-all LN pattern nevertheless matches that of a GHZ state.
        u, v = np.eye(4)[[0, 3]]
        plus = np.kron(u+v, [1, 0]) / 2
        minus = np.kron(u-v, [0, 1]) / 2
        rho = np.outer(plus, plus) + np.outer(minus, minus)
        for pair in ((0, 1), (0, 2), (1, 2)):
            self.assertEqual(log_negativity(reduced(rho, (2, 2, 2), pair), 2, 2), 0)
        self.assertAlmostEqual(log_negativity(rho, 2, 4), 1.)


class RevivalTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        p = preset(2)
        cls.drive, cls.eta, cls.q = p["drive"], p["eta"], p["nc"] + 1
        weights, _ = clos_ed._thermal_weights(2, p["nc"], p["nbar"])
        cls.d = weights.size
        h = clos_ed.hamiltonian(2, p["nc"], p["omega"], .54, cls.drive, 0,
                                weights=np.full(2, 1/np.sqrt(2)))
        energy, cls.v = eigh(h)
        cls.flip = h[:cls.d, cls.d:]
        cls.phase = -2j*np.pi*energy / cls.drive  # per bare period
        cls.start = cls.v[:cls.d].conj().T * np.sqrt(weights)

    def state(self, periods):
        return self.v @ (np.exp(periods * self.phase)[:, None] * self.start)

    def test_peak_balance(self):
        groups = transition_groups((self.q, self.q))

        def channels(x):
            s = self.state(x)
            coherence = s[:self.d].conj() @ s[self.d:].T
            rates = 4*np.pi * (self.flip * coherence).imag
            return np.bincount(groups.ravel(), weights=rates.ravel())

        # Independent derivative in physical time from the spectral population.
        up = self.v[:self.d]
        coeff = (self.start @ self.start.conj().T) * (up.conj().T @ up).T
        derivative = self.drive * (self.phase[:, None] - self.phase[None, :]) * coeff

        def slope(x):
            phase = np.exp(x * self.phase)
            return (phase @ derivative @ phase.conj()).real

        self.assertGreater(slope(2.95), 0)
        self.assertLess(slope(3), 0)
        peak = brentq(slope, 2.95, 3)
        self.assertAlmostEqual(peak, 2.97703596, delta=1e-8)
        np.testing.assert_allclose(channels(peak), [.21111347, -.02017570, -.20086919, .00993142],
                                   rtol=0, atol=1e-8)
        for x in (2.95, peak, 3.):
            self.assertAlmostEqual(channels(x).sum(), slope(x), delta=1e-10)

    def test_dressed_partition(self):
        # Use a unitary finite transformation. The Hamiltonian stays projected.
        q, d = self.q, self.d
        u = np.kron(*(finite_displacement(q-1, -eta/2) for eta in self.eta))
        bare = self.state(3.)
        dressed = np.vstack((u @ bare[:d], u.conj().T @ bare[d:]))
        self.assertAlmostEqual(np.linalg.norm(dressed)**2, 1., delta=1e-12)
        self.assertAlmostEqual(np.linalg.norm(dressed[:d])**2,
                               np.linalg.norm(bare[:d])**2, delta=1e-12)

        def pair_ln(s):
            rho = s @ s.conj().T
            return [log_negativity(reduced(rho, (2, q, q), [0, j]), 2, q) for j in (1, 2)]

        np.testing.assert_allclose(pair_ln(bare), [.038135432, .011852130], atol=1e-9, rtol=0)
        np.testing.assert_allclose(pair_ln(dressed), [3.0333e-7, .013481032], atol=1e-9, rtol=0)


if __name__ == "__main__":
    unittest.main()
