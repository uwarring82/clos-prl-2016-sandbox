# SPDX-License-Identifier: MIT
"""Check MPS sensitivity records and guard against incompatible comparisons."""
import json
from pathlib import Path
import sys
import unittest
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import cap96


def read(path):
    return json.loads(path.read_text())


class References(unittest.TestCase):
    def check_equal(self, actual, expected):
        if isinstance(expected, dict):
            self.assertEqual(actual.keys(), expected.keys())
            for key, value in expected.items():
                self.check_equal(actual[key], value)
        elif isinstance(expected, (list, float)):
            np.testing.assert_allclose(actual, expected, rtol=2e-13, atol=1e-14)
        else:
            self.assertEqual(actual, expected)

    def test_published_results(self):
        records = read(HERE / "cap96.json")
        self.assertEqual([r["N"] for r in records], [4,5])
        for r in records:
            n = r["N"]
            self.check_equal(cap96.compare(n), r)
            # Direct checks on the two recorded vectors, independent of the metric function.
            a,b = [read(cap96.DATA / "mps" / f"n{n}_{cap}_2.json")["sz"] for cap in (64,96)]
            changes = [abs(u-v) for u, v in zip(a,b,strict=True)]
            self.assertEqual(len(changes), 131)
            self.assertEqual(max(changes), r["cap_96_minus_64"]["max_abs"])
            self.assertEqual(max(changes[:66]), r["cap_96_minus_64"]["max_to_6_5"])
            self.assertEqual(max(changes[90:]), r["cap_96_minus_64"]["max_from_9"])
            self.assertFalse(r["within_cap_tolerance"])
            self.assertGreater(max(changes), 0.001)
            self.assertLess(max(changes), 0.003)

    def test_invalid_inputs(self):
        path = cap96.DATA / "n5.json"
        doc = read(path)
        row = read(cap96.DATA / "mps" / "n5_96_2.json")
        for change in (dict(substeps=1), dict(cap_per_spin=64), dict(source_sha256="wrong"),
                       dict(cutoffs=[4]*5), dict(sz=row["sz"][:-1]),
                       dict(sz=[float("nan")]*131), dict(max_gap=0.0)):
            with self.assertRaises(ValueError):
                cap96.validate(row | change,5,96,path,doc["runs"]["typical_converged"],
                               np.asarray(doc["periods"]))


if __name__ == "__main__":
    unittest.main()
