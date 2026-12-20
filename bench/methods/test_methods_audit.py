# SPDX-License-Identifier: MIT
"""Independent checks for the PR #20 post-hoc diagnostics."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import propagators as prop  # noqa: E402
from audit_methods import coordinates  # noqa: E402
from spectator_control import CUTS, phase_columns, read, saved_stats  # noqa: E402


class Audit(unittest.TestCase):
    def test_population(self):
        d = coordinates()
        self.assertEqual(d["cells"], 31)
        self.assertEqual(d["matches"], dict(thermal=14, sqrt_finite=31, sqrt_infinite=31))
        for row in d["rows"]:
            if row["row"] == "2":
                n = row["N"]
                q = [row["cutoff"]+1]*n
                p = prop.thermal_weights(prop.TABLE3[n][2], q, renormalise=False)
                self.assertAlmostEqual(row["thermal"], p.sum(), places=12)
                nb = np.array(prop.TABLE3[n][2])
                r = nb / (1 + nb)
                denom = np.prod(np.sqrt(1-r)/(1-np.sqrt(r)))
                self.assertAlmostEqual(row["sqrt_infinite"], np.sqrt(p).sum()/denom, places=12)

    def test_replay_actual_phases(self):
        # Capture t=0 amplitudes in the original implementation. A norm-only
        # comparison would miss an indexing error or a different random seed.
        data = read("n5.json")
        p, runs = data["parameters"], data["runs"]
        ref, hybrid = runs["typical_converged"], runs["hybrid_spectator_mode5"]
        model = prop.SpinModes(p["omega"][:4], p["eta"][:4], p["Om"], CUTS)
        a, b, draws = phase_columns(model, p["nbar"], ref, hybrid)
        cols = []

        def intercept(m, x):
            idx = np.ravel_multi_index(np.indices(model.q).reshape(4, -1), m.q[:4])
            v = x[0].reshape(-1, m.q[-1], x.shape[-1])[idx]
            cols.append(v.reshape(len(idx), -1))
            return np.ones(x.shape[-1])

        with patch.object(prop.SpinModes, "sz", intercept):
            m = prop.SpinModes(p["omega"], p["eta"], p["Om"], ref["cutoffs"])
            prop.evolve_typical(m, p["nbar"], [0.], R=16, seed=7, grid=[30]*5)
            prop.evolve_spectators(p, ref["cutoffs"], [4], [0.], R=2, S=16, window=3, seed=3)
        f = cols[0]
        np.testing.assert_allclose(f/np.linalg.norm(f), a, atol=1e-14, rtol=0)
        h = np.hstack([v[:, 2*min(n, 3):2*min(n, 3)+2] for v, n in zip(cols[1:], draws)])
        np.testing.assert_allclose(h/np.linalg.norm(h), b, atol=1e-14, rtol=0)

    def test_ignore_deterministic_time(self):
        data = read("n5.json")
        a, b = [data["runs"][k] for k in ("typical_converged", "hybrid_spectator_mode5")]
        r = saved_stats(np.array(data["periods"]), a, b)
        self.assertAlmostEqual(r["peak_period"], 2.5)
        self.assertAlmostEqual(r["nominal_z_rms_positive_t"], 1.2788621257)
        self.assertAlmostEqual(r["peak_abs_z"], 2.7361527222)

    def test_paired_record(self):
        data = read("n5.json")
        for name in ("window", "window_full"):
            obj = read(f"mps/{name}.json")
            a, b = (np.array([row[key] for row in obj["rows"]]) for key in ("full", "window"))
            self.assertEqual(a.shape, (16, 2, 2))
            self.assertLess(obj["max_norm2_drift"], 1e-9)
            np.testing.assert_allclose((a-b).mean(axis=(0, 2)), obj["paired_mean"], atol=1e-14)
            for x, key in ((a-b, "paired_se"), (b, "window_se")):
                se = x.mean(axis=2).std(axis=0, ddof=1)/np.sqrt(len(x))
                np.testing.assert_allclose(se, obj[key], atol=1e-14)
            if name == "window_full":
                old = np.asarray(data["runs"]["hybrid_spectator_mode5"]["sz"])
                np.testing.assert_allclose(old[[25, 63]], b.mean(axis=(0, 2)), atol=1e-9, rtol=0)


if __name__ == "__main__":
    unittest.main()
