# SPDX-License-Identifier: MIT
# Provenance: written with AI assistance (Claude Sonnet 5.5) in December 2026 for the Clos et al. 2016 reproduction.
import json, tempfile, unittest
from pathlib import Path
import numpy as np
import stats_clos


class TestStats(unittest.TestCase):
    def test_rabi_limit_matches_analytic_and_reference_roundtrip(self):
        # eta1 = 0: sigma_z(t) = (wz^2 + Om^2 cos(2 pi Rabi t)) / Rabi^2; the reference is built from the same law, so rms must be ~0.
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            Om, a, b, n = 0.7, 1.0, 5.0, 60
            t = np.linspace(a / Om, b / Om, n)
            rows = []
            for wz in (0.0, 0.3):
                R = np.hypot(wz, Om)
                s = (wz**2 + Om**2 * np.cos(2 * np.pi * R * t)) / R**2
                rows.append((wz, s.mean(), s.std(ddof=1)))
            np.savetxt(d / "ref.txt", rows)
            p = dict(N=1, nc=3, w1=1.1, Om=Om, eta1=0.0, nbar=0.4, window_tau=[a, b], npts=n, modes="chain", reference="ref.txt")
            _, s = stats_clos.run(p, d)
            self.assertLess(s["rms_mu"], 1e-9); self.assertLess(s["rms_delta"], 1e-9)

    def test_mf_equals_dense(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            np.savetxt(d / "ref.txt", [(0.1, 0.0, 0.0), (0.4, 0.0, 0.0)])
            p = dict(N=2, nc=4, w1=0.7, Om=0.9, eta1=0.4, nbar=[0.3, 0.8], window_tau=[1, 4], npts=30, reference="ref.txt")
            r1, _ = stats_clos.run(p, d)
            r2, _ = stats_clos.run(dict(p, method="mf"), d)
            np.testing.assert_allclose(r1[:, 2], r2[:, 2], atol=1e-8)


if __name__ == "__main__":
    unittest.main()
