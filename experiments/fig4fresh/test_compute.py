# SPDX-License-Identifier: MIT
"""Synthetic checks of support embedding and separation of the two ED passes."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compute as c


class TwoStage(unittest.TestCase):
    def test_grid(self):
        for n, endpoints in [(2, (.053, .953)), (3, (.063, 1.143))]:
            self.assertEqual((c.detuning(n, 0), c.detuning(n, 9)), endpoints)
        with self.assertRaises(ValueError):
            c.detuning(3, 10)

    def test_bridge(self):
        means = (.3, 1., .7)
        w = c.weights(means, 3, 2).reshape((4,)*3)
        p, r = c.ed._thermal_weights(3, 2, means)
        np.testing.assert_allclose(w[:3, :3, :3].ravel(), p*r, rtol=1e-14)
        self.assertEqual(np.count_nonzero(w), 27)
        self.assertAlmostEqual(w.sum(), r)
        with self.assertRaises(ValueError):
            c.weights(means, 2, 3)

    def test_two_passes_and_mass(self):
        up = np.linalg.qr(np.random.default_rng(42).normal(size=(8, 8)))[0][:4]
        w = c.weights([.3, .7], 1, 1)
        # Exact and near degeneracies exercise energy grouping in both passes.
        e = np.array([0., 0., .1, .2, .2+5e-11, .33, .71, .91])
        with patch.object(c.ed, "_spin_trace", side_effect=AssertionError), \
                patch.object(c.ed, "_sorted_lines", side_effect=AssertionError):
            features = c.dimensions(e, up, w, 1.)
        targets = c.targets(e, up, w, 1.)
        rescaled = c.targets(e, up, .5*w, 1.)
        for t in ("inf", "12"):
            self.assertNotIn("sd", features[t])
            for k, v in features[t].items():
                self.assertAlmostEqual(v, targets[t][k])
            for k, factor in (("component", .5), ("mixed", 4), ("sd", .5)):
                self.assertAlmostEqual(targets[t][k] * factor, rescaled[t][k])
        self.assertNotIn("trace", features)
        trace = np.array(targets["trace"])
        self.assertEqual(len(trace), 481)
        self.assertAlmostEqual(trace[::2].std(ddof=1), targets["12"]["sd"])
        self.assertAlmostEqual(trace.std(ddof=1), targets["12"]["sd40"])
        self.assertEqual(targets["inf"]["energy_groups"], 6)
        self.assertEqual(targets["inf"]["energy_groups_fine"], 7)


if __name__ == "__main__":
    unittest.main()
