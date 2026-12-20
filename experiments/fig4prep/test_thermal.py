# SPDX-License-Identifier: MIT
"""Checks of the purity pass against archived nominal records. No changed-preparation spin."""
import json
from math import isclose
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import thermal
from thermal import fresh, ROOT, OUT


class Purity(unittest.TestCase):
    def test_nominal_two_ions_reproduce_archive(self):
        """The mixed-only kernel returns the archived nominal dimensions."""
        saved = json.loads((ROOT / "results/fig4fresh/runs/t2_0.json").read_bytes())["boxes"]["high"]
        energy, up, drive, _, _ = thermal.spectrum(2, 22, fresh.detuning(2, 0))
        q = thermal.mixed_q(energy, up, fresh.weights(saved["nbar"], 22, 22), drive)
        self.assertTrue(isclose(1 / q["inf"], saved["inf"]["mixed"], rel_tol=1e-10))
        self.assertTrue(isclose(1 / q["12"], saved["12"]["mixed"], rel_tol=1e-10))

    def test_bounds_and_stationary_limit(self):
        """Q(inf) <= Q(12) <= Q(0), with equality for an undriven spin."""
        frozen = json.loads((OUT / "frozen.json").read_bytes())
        energy, up, drive, _, _ = thermal.spectrum(2, 22, fresh.detuning(2, 3))
        for arm, means in thermal.arms(2).items():
            w = fresh.weights(means, 22, 22)
            q = thermal.mixed_q(energy, up, w, drive)
            self.assertTrue(isclose(w @ w, frozen["arms"][arm]["purity"], rel_tol=1e-12))
            self.assertLessEqual(q["inf"], q["12"] * (1 + 1e-12))
            self.assertLessEqual(q["12"], (w @ w) * (1 + 1e-12))
        m = 23 * 23
        w = fresh.weights([0.3, 1.0], 22, 22)
        e = np.arange(2 * m, dtype=float)
        q = thermal.mixed_q(e, np.eye(m, 2 * m), w, 1.0)
        self.assertTrue(isclose(q["inf"], w @ w, rel_tol=1e-12))
        self.assertTrue(isclose(q["12"], w @ w, rel_tol=1e-12))

    def test_swap_preserves_initial_purity_and_mass(self):
        a, b = (fresh.weights(x, 22, 22) for x in ([0.3, 1.0], [1.0, 0.3]))
        self.assertTrue(isclose(a @ a, b @ b, rel_tol=1e-13))
        self.assertTrue(isclose(a.sum(), b.sum(), rel_tol=1e-13))
        self.assertFalse(np.allclose(a, b))

    def test_arm_grid(self):
        self.assertEqual({n: sorted(thermal.arms(n)) for n in (2, 3)},
                         {2: ["double2", "half2", "swap2"], 3: ["half3"]})


if __name__ == "__main__":
    unittest.main()
