"""Small analytic controls and cached-sample checks for the entanglement layer."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.linalg import eigvalsh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from entanglement import entanglement, log_negativity, trace_bound
from entanglement_data import chunk
from reference import entropy, reduced


def diagnostics(columns, dims):
    states = np.column_stack(columns).astype(complex)
    rho = states @ states.conj().T
    singles = [entropy(eigvalsh(reduced(rho, dims, [k]))) for k in range(len(dims))]
    env = entropy(eigvalsh(reduced(rho, dims, range(1, len(dims)))))
    return entanglement(rho, states, dims, singles, env, entropy(eigvalsh(rho)))


class EntanglementTests(unittest.TestCase):
    def test_qubit_qudit_pure(self):
        for p in (0., .2, .5):
            psi = np.zeros(10, complex)
            psi[2], psi[9] = np.sqrt(p), 1j*np.sqrt(1-p)
            result = diagnostics([psi], (2, 5))
            expected = np.log2(1 + 2*np.sqrt(p*(1-p)))
            self.assertAlmostEqual(result["ln"][0], expected, places=12)
            self.assertEqual(result["ln"][0], result["lnAll"])
            bits = entropy(np.array([p, 1-p]))
            self.assertAlmostEqual(trace_bound(expected), bits, places=12)
            np.testing.assert_allclose(result["ef"], [bits, bits], atol=1e-12)

    def test_same_classical_state_two_decompositions(self):
        u, v = np.eye(4)[[0, 3]]
        product = diagnostics([u/np.sqrt(2), v/np.sqrt(2)], (2, 2))
        bell = diagnostics([(u+v)/2, (u-v)/2], (2, 2))
        self.assertEqual(product["lnAll"], 0)
        self.assertEqual(bell["lnAll"], 0)
        self.assertEqual(product["ef"], [0, 0])
        np.testing.assert_allclose(bell["ef"], [0, 1], atol=1e-12)

    def test_ghz_joint_only(self):
        u, v = np.eye(8)[[0, 7]]
        result = diagnostics([(u+1j*v)/np.sqrt(2)], (2, 2, 2))
        self.assertEqual(result["ln"], [0, 0, 0])
        self.assertAlmostEqual(result["lnAll"], 1.)
        np.testing.assert_allclose(result["ef"], [1., 1.], atol=1e-12)

    def test_mode_pair_only(self):
        # Spin is fixed. Two qutrits share a maximally entangled state.
        psi = np.zeros(18)
        psi[[0, 4, 8]] = 1/np.sqrt(3)
        result = diagnostics([psi], (2, 3, 3))
        np.testing.assert_allclose(result["ln"], [0., 0., np.log2(3)], atol=1e-12)
        self.assertEqual(result["lnAll"], 0)
        self.assertEqual(result["ef"], [0, 0])

    def test_werner_threshold(self):
        psi = np.array([0, 1, -1, 0])/np.sqrt(2)
        for p in (0, 1/3, .6, 1):
            rho = p*np.outer(psi, psi)+(1-p)*np.eye(4)/4
            result = log_negativity(rho, 2, 2)
            self.assertAlmostEqual(result, np.log2(max(1, (1+3*p)/2)), places=12)

    def test_cached_samples(self):
        for n in (1, 2, 3):
            with self.subTest(n=n):
                cache = json.loads((HERE / f"entanglement{n}.json").read_text())
                self.assertEqual(len(cache), 261)
                for frame in cache:
                    lo, hi = frame["ef"]
                    self.assertTrue(0 <= lo <= hi <= 1)
                    self.assertTrue(0 <= frame["lnAll"] <= 1+1e-10)
                    self.assertTrue(max(frame["ln"][:n]) <= frame["lnAll"]+1e-10)
                    self.assertEqual(len(frame["ln"]), n*(n+1)//2)
                self.assertEqual(cache[0]["lnAll"], 0)
                self.assertEqual(cache[0]["ef"], [0, 0])
                samples, _ = chunk(n, 59, 61)
                for i, sample in enumerate(samples, 59):
                    for key in ("ln", "lnAll", "ef"):
                        np.testing.assert_allclose(sample[key], cache[i][key],
                                                   rtol=0, atol=1e-9)


if __name__ == "__main__":
    unittest.main()
