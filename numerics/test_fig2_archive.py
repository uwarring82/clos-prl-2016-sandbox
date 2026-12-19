# SPDX-License-Identifier: MIT
"""Exercise the archive replay in the existing numerics test job."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


class TestArchive(unittest.TestCase):
    def test_baseline_and_boundary_controls(self):
        # The runner checks each point for both propagators before printing JSON.
        raw = subprocess.check_output([sys.executable, "-I", "experiments/fig2_archive.py"],
                                      cwd=ROOT)
        record = json.loads(raw)
        self.assertEqual(record["grid"]["points"], 201)
        cases = record["cases"]
        expected = {"baseline": 0.09465963104593585,
                    "projected_20": 0.00049945173313, "finite_20": 0.00049942889806,
                    "projected_10": 0.00054399967345}
        for name, rms in expected.items():
            self.assertAlmostEqual(cases[name]["rms"], rms, delta=1e-10)
        match = cases["finite_10"]
        self.assertAlmostEqual(match["eta"], 0.531030959547895, delta=1e-14)
        self.assertLess(match["max_abs"], 1e-10)
        self.assertLess(record["cross_check"]["max_abs_vs_ed"], 1e-10)

    def test_reject_modified_trace(self):
        from experiments.fig2_archive import checked_bytes, TRACE, TRACE_SHA
        with tempfile.TemporaryDirectory() as tmp:
            copy = Path(tmp) / TRACE.name
            copy.write_bytes(TRACE.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                checked_bytes(copy, TRACE_SHA)
