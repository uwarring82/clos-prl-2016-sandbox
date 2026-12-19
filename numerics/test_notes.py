# SPDX-License-Identifier: MIT
"""Offline verification invokes no external services and needs no article PDF."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
from verify_notes import verify_files


class TestNotes(unittest.TestCase):
    def test_signed_notes(self):
        subprocess.run([sys.executable, "-I", "tools/verify_notes.py",
                        "2026-12-18-comparison", "2026-12-18-fig3"], cwd=ROOT, check=True)

    def test_tampered_result(self):
        text = (ROOT / 'notes/2026-12-18-comparison.md').read_text(encoding="utf-8")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            (root / "experiments").mkdir()
            (root / "experiments/clos_figure_check.py").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "mismatch"):
                verify_files(root, text)

    def test_fig3_archive(self):
        replay = subprocess.run([sys.executable, "-I", "experiments/fig3_provenance.py"],
                                cwd=ROOT, capture_output=True, text=True, check=True)
        a = json.loads(replay.stdout)["old_table"]
        self.assertEqual(a["finite_6"]["count"], 37)
        self.assertEqual(a["finite_6"]["samples"], 201)
        for key in ("mu", "delta"):
            self.assertLess(a["finite_6"][key]["max_abs"], 1e-10)
            self.assertGreater(a["drop_transient"][key]["rms"], .01)
            self.assertGreater(a["finite_20"][key]["rms"], 1e-4)

    def test_fig3_summary(self):
        # The manuscript and the external checkout are optional and stay
        # outside CI. Confirm the coverage of the signed run records here.
        def record(name):
            return json.loads((ROOT / "results/fig3" / (name+".json")).read_text())

        dashed = record("legacy")["dashed_fig3a"]
        self.assertEqual(sum(r["knots"] for r in dashed), 103)
        self.assertEqual(sum(r["sweep"]["rows"] for r in dashed), 1651)
        for series in dashed:
            self.assertLess(series["max_mu"], 1e-4)
            self.assertLess(series["sweep"]["max_abs_summary_minus_width_minus_last"], 1e-12)
        selection = record("selection")
        self.assertEqual([sum(row[k] for row in selection)
                          for k in ("fig3", "fig8", "fig4", "strict")], [97, 93, 58, 56])
        exceptions = [(r["N"], item["MHz"]) for r in selection for item in r["strict_exceptions"]]
        self.assertEqual(exceptions, [(3, 1.2), (4, 1.6)])
        modes = record("modes")
        for n in ("N2", "N3"):
            entry = modes[n]
            self.assertEqual(entry["old_table"]["count"], 37)
            self.assertLess(entry["old_table"]["full"]["mu"]["max_abs"], 1e-9)
            self.assertEqual(len(entry["author_v2"]["rows"]), 61)
        self.assertEqual(len(record("one-ion")["author_v2"]["rows"]), 62)
        self.assertEqual(len(record("four")["rows"]), 32)

        series = [record("one-ion")["author_v2"], modes["N2"]["author_v2"],
                  modes["N3"]["author_v2"], record("four")]
        misses = [(n, row[0]) for n, data in enumerate(series, 1)
                  for row in data["rows"] if abs(row[3]) > 3e-5 or abs(row[4]) > 1e-5]
        self.assertEqual(misses, [(4, 2.78), (4, 2.86)])
        for label, script in [("one-ion", "provenance"), ("modes", "modes"),
                              ("four", "four"), ("tail", "tail")]:
            path = ROOT / "experiments" / f"fig3_{script}.py"
            self.assertEqual(record(label)["script_sha256"], sha256(path.read_bytes()).hexdigest())
        four = ROOT / "results/fig3/four.json"
        self.assertEqual(record("tail")["baseline_sha256"], sha256(four.read_bytes()).hexdigest())
