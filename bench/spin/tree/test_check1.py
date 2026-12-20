# SPDX-License-Identifier: MIT
"""Negative controls run on copies of the Julia archives, without simulation."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check1


class AuditTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.two = check1.load_rows(2)
        cls.three = check1.load_rows(3)
        cls.first = "n2_zero_primary_10_13-18_2"

    def test_complete_zero_then_drop_lowest_cap(self):
        report, trace = check1.verify(2, self.two)
        self.assertEqual(report["settings"]["zero"]["status"], "pass")
        self.assertIn("zero", trace)
        rows = self.two.copy()
        del rows[self.first]
        report, trace = check1.verify(2, rows)
        self.assertFalse(report["passed"])
        self.assertEqual(report["settings"]["zero"]["missing_initial_caps"], [10])
        self.assertNotIn("zero", trace)

    def test_changed_metadata_rejected(self):
        for field in ("drive_MHz", "bias_MHz", "eta", "mode_MHz", "mode_order",
                      "cutoffs", "bonds", "shape", "input_sha256", "z"):
            with self.subTest(field=field):
                rows = self.two.copy()
                r = rows[self.first] = deepcopy(rows[self.first])
                if field in ("drive_MHz", "bias_MHz"):
                    r[field] += 0.1
                elif field in ("eta", "mode_MHz"):
                    r[field][0] *= -1
                elif field == "mode_order":
                    r[field].reverse()
                elif field == "cutoffs":
                    r[field] = [15,16]  # larger first cutoff hides smaller second under tuple ordering
                elif field == "bonds":
                    r[field][0][-1] += 1
                elif field == "shape":
                    r[field] = "frequency"
                elif field == "input_sha256":
                    r[field].clear()
                else:
                    r[field][1] = float("nan")
                with self.assertRaises(ValueError):
                    check1.verify(2, rows)

    def test_missing_detuning_cannot_pass(self):
        rows = {k:v for k,v in self.two.items() if "_minus_" not in k}
        report, _ = check1.verify(2, rows)
        self.assertFalse(report["passed"])
        self.assertEqual(report["settings"]["minus"]["status"], "incomplete")

    def test_bad_grouping_and_missing_alternate(self):
        rows = {k:v for k,v in self.three.items() if v["shape"] == "primary"}
        report, _ = check1.verify(3, rows)
        self.assertFalse(report["passed"])
        self.assertEqual(report["settings"]["zero"]["alternate_topology"]["status"], "missing")
        key = next(iter(rows))
        rows[key] = deepcopy(rows[key])
        rows[key]["mode_order"] = [1,2,3]
        with self.assertRaisesRegex(ValueError, "mode grouping"):
            check1.verify(3, rows)


if __name__ == "__main__":
    unittest.main()
