# SPDX-License-Identifier: MIT
"""Fast independent checks of archived records without requiring Julia or OQuPy."""
import hashlib
import json
from pathlib import Path
import sys
import unittest
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(HERE))
import score


def load(path):
    return json.loads((HERE / path).read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Records(unittest.TestCase):
    def assert_pins(self, data):
        for name, digest in data["input_sha256"].items():
            self.assertEqual(sha(ROOT/name), digest, name)

    def test_native_grids(self):
        r = load("reference/stage0.json")
        self.assert_pins(r)
        ref = ROOT/"numerics/params/ref"
        archive = np.loadtxt(ref/"1ion_wz0_num_nc20.dat")
        measured = np.loadtxt(ref/"1ion_wz0_exp.dat")
        self.assertEqual(r["archive_rows"], list(range(201)))
        self.assertEqual(r["prezero_rows"], [0])
        self.assertEqual(r["measured_rows"], list(range(1,100)))
        np.testing.assert_array_equal(np.c_[r["archive_x"],r["archive_z"]],archive)
        np.testing.assert_array_equal(r["prezero"],measured[:1])
        np.testing.assert_array_equal(np.c_[r["measured_x"],r["measured_z"],
                                            r["measured_error"]],measured[1:])
        np.testing.assert_allclose(r["replay_archive"],archive[:,1],atol=2e-12,rtol=0)
        self.assertGreater(np.max(np.abs(np.subtract(r["archive_ed"],r["archive_z"]))),.2)

    def test_references(self):
        for n in (1,2,3):
            r=load("reference/stage0.json" if n==1 else f"reference/n{n}.json")
            self.assert_pins(r)
            np.testing.assert_allclose(r["x"], np.arange(131)/10, rtol=0, atol=1e-14)
            if n < 3:
                self.assertEqual(r["detuning_MHz"],{"zero":0.0,"plus":0.7,"minus":-0.7})
                self.assertGreater(np.max(abs(np.subtract(r["plus"],r["minus"]))),.1)
            for k in r["detuning_MHz"]:
                high,low=(r["high_cutoff"][k],r[k]) if n==1 else (r[k],r["low"][k])
                for y in (low,high):
                    self.assertEqual(len(y),131)
                    self.assertAlmostEqual(y[0],1.0,places=10)
                    self.assertLessEqual(np.max(abs(np.array(y))),1+1e-10)
                delta=np.max(abs(np.subtract(high,low)))
                self.assertAlmostEqual(delta,r["checks"][k]["max_cutoff_change"],places=13)
                if n<3:
                    mapped=r["mapped_cutoff_60" if n==1 else "mapped"][k]
                    np.testing.assert_allclose(high,mapped,atol=2e-6,rtol=0)

    def test_niba(self):
        r = load("reference/stage0.json")
        summary = load("niba/records/summary.json")
        record = load("niba/records/"+summary["final_run"])
        self.assert_pins(record)
        self.assertEqual(record["traces"],load("niba/trace.json"))
        results = score.evaluate(r, {"niba":record["traces"]})
        self.assertTrue(summary["self_converged"])
        self.assertFalse(results["niba"]["within_ed_tolerance"])
        self.assertEqual(results["niba"]["plus"]["outside_physical_range"],26)
        self.assertEqual(results["archive"]["nominal"]["window"]["n"],177)
        self.assertEqual(results["measured"]["replay"]["published_comparison"]["n"],82)

    def test_saved_scores(self):
        ref = load("reference/stage0.json")
        traces = {m:load(m+"/trace.json") for m in ("niba","tree")}
        archived = load("results/stage0/scores.json")
        for path, digest in archived.pop("input_sha256").items():
            self.assertEqual(sha(HERE/path), digest)
        fresh = score.evaluate(ref, traces)
        for k in ("tree", "niba"):
            for name in ("zero", "plus", "minus", "signed_contrast",
                         "archive_vs_ed", "measured_vs_ed"):
                a,b = archived[k][name],fresh[k][name]
                self.assertEqual(a["signed"],b["signed"])
                for key in ("rms","max_abs","peak_x"):
                    self.assertAlmostEqual(a[key],b[key],places=13)
            for series in ("archive","measured"):
                for window, data in fresh[series][k].items():
                    self.assertEqual(data["signed"],archived[series][k][window]["signed"])
        self.assertTrue(fresh["tree"]["within_ed_tolerance"])
        self.assertTrue(load("tree/report.json")["pass_stage0"])
        self.assertEqual(set(traces["tree"]),set(traces["niba"]))

    def test_tempo_prefixes_and_control(self):
        summary = load("tempo/summary.json")
        self.assertEqual(len(summary["long"]),6)
        for name, row in summary["long"].items():
            self.assertIn(row["status"],{"interrupted_checkpoint","resource_stop"})
            self.assertLess(row["last_step"],row["target"])
            raw=load("tempo/"+name)
            if raw["method"]=="pt":
                self.assertEqual(raw["traces"],{})
            else:
                z=raw["traces"][raw["case"]]["z"]
                self.assertEqual(len(z),row["last_step"]+1)
            self.assertLess(raw["integral_max_error"],1e-12)
        self.assertEqual(len(summary["short"]),5)
        for case in ("zero","plus","minus"):
            fine = summary["short"]["01_8"][case]
            for key in ("direct","pt"):
                self.assertLess(fine[key]["four_points"]["max_abs"],.00024)
                self.assertEqual(len(fine[key]["residuals"]),4)

    def test_julia_packages(self):
        lock = json.loads((ROOT / "tools/scan_allow.json").read_text())
        for path in ("bench/spin/tree/Manifest.toml","bench/spin/tree/Project.toml"):
            self.assertEqual(sha(ROOT / path), lock["julia_sha256"][path])

    def test_reject_partial_trace(self):
        with self.assertRaises(ValueError):
            score.stats([0., .1], [1.], [1.,0.])
        with self.assertRaises(ValueError):
            score.stats([0., .1], [1.,np.nan], [1.,0.])


if __name__ == "__main__":
    unittest.main()
