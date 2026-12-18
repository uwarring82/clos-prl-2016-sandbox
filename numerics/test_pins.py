"""Regression pins from the 2026-12-17 reference run (Fig. 2, N=1, wz=0, dense, nc=20).

These values pin the code's own output so that later edits are noticed. They are
NOT a statement of agreement with the paper or with the 2015 numerics.
"""
import json
import tempfile
import unittest
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PINS = dict(
    parameter_sha256="84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994",
    rms_difference=0.09465963104593585,   # vs reference/1ion_wz0_num_nc20.dat (2015 numerics), unexplained
    retained=0.9999999598054546,
    sz_0=0.9999999999999807,
    sz_100=-0.2993825650253946,
    sz_200=-0.22156503611955422,
)


class TestPins(unittest.TestCase):
    def test_fig2_n1_reference_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            params = Path(tmp) / "params"
            shutil.copytree(HERE / "params", params,
                            ignore=shutil.ignore_patterns("out_*"))
            subprocess.run([sys.executable, str(HERE / "run_clos.py"),
                            str(params / "fig2_N1_dense.json")], check=True, cwd=HERE)
            r = json.loads((params / "out_dense" / "result.json").read_text())
        c = r["curves"][0]
        self.assertEqual(r["parameter_sha256"], PINS["parameter_sha256"])
        self.assertAlmostEqual(c["rms_difference"], PINS["rms_difference"], delta=1e-6)
        self.assertAlmostEqual(c["retained"], PINS["retained"], delta=1e-9)
        self.assertAlmostEqual(c["sz"][0], PINS["sz_0"], delta=1e-9)
        self.assertAlmostEqual(c["sz"][100], PINS["sz_100"], delta=1e-6)
        self.assertAlmostEqual(c["sz"][200], PINS["sz_200"], delta=1e-6)


if __name__ == "__main__":
    unittest.main()
