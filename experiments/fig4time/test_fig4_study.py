# SPDX-License-Identifier: MIT
"""Synthetic, independent driver tests. No physical setting is simulated."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fig4_study as study


def fake(n, det, nc):
    z = np.sin(np.arange(481)*0.07) * (0.25 + 0.1*det)
    windows = []
    for t in (6, 12, 24):
        sd = {str(r): float(z[:t*20+1:20//r].std(ddof=1)) for r in (10, 20)}
        windows.append(dict(length=t, d_component=n+det+1, d_mixed=n+det+2, sd=sd))
    row = dict(n=n, nc=nc, detuning_MHz=det, dimension=2*(nc+1)**n, start=1.0,
               tol_MHz=1e-10, samples_per_period=20, trace=z.tolist(), windows=windows)
    for k, v in (("sd", 0.1+det), ("d_component", n+det+3), ("d_mixed", n+det+4)):
        for suffix in ("", "_fine", "_coarse"):
            row[k+"_inf"+suffix] = v
    return row


class Driver(unittest.TestCase):
    def test_slope_and_folds(self):
        n = np.repeat([1, 2, 3], 3)
        d = np.arange(2, 11)
        y = np.exp(0.3*n)*d**(-0.45)
        fit = study.regression(n, d, y, True)
        self.assertAlmostEqual(fit["p"], 0.45)
        self.assertAlmostEqual(fit["loo_log_rmse"], 0)
        self.assertGreater(study.regression(n, d, y, False)["loo_log_rmse"], 0.01)
        with self.assertRaises(ValueError):
            study.regression(n[:7], d[:7], y[:7], True)  # lone N=3 test row
        # Independently check pooled predictions by the hat diagonal identity.
        x = np.log(d)
        h = 1/len(x) + (x-x.mean())**2 / np.sum((x-x.mean())**2)
        err = np.log(y)-np.polyval(np.polyfit(x, np.log(y), 1), x)
        self.assertAlmostEqual(study.regression(n, d, y, False)["loo_log_rmse"],
                               np.sqrt(np.mean((err/(1-h))**2)))

    def test_independent_limits_and_clock(self):
        lo, hi = fake(1, 0, 20), fake(1, 0, 30)
        study.validate(hi, 1, 0, 30)
        lo["windows"][0]["d_component"] *= 1.006
        lo["windows"][1]["d_mixed"] *= 0.994
        lo["sd_inf"] *= 1.011
        hi["windows"][2]["sd"]["10"] *= 1.1
        check = study.compare_boxes(lo, hi)
        self.assertEqual(check["failed"]["d_component"], ["6"])
        self.assertEqual(check["failed"]["d_mixed"], ["12"])
        self.assertEqual(check["failed"]["sd"], ["inf"])
        self.assertIn("24", check["failed"]["cadence"])
        with self.assertRaises(AssertionError):
            study.validate(hi, 1, 0, 30)

    def test_crossed_placebo(self):
        rows = [fake(n, det, 30) for n in (1, 2) for det in (0, 0.4, 0.8, 1.2)]
        for row in rows:
            for j, w in enumerate(row["windows"], start=1):
                d = 2+np.exp(j*row["detuning_MHz"])
                w["d_component"] = d
                w["sd"]["20"] = row["n"]*d**(-0.3)
        a = study.models(rows, 20, True)["d_component"]
        error = a["loo_log_rmse"]
        self.assertAlmostEqual(error["matched"], 0)
        self.assertGreater(error["mismatched"], 0.001)
        scores = a["fits_by_sd_then_dimension_duration"]
        mismatches = [scores[t][u]["loo_log_rmse"] for t in ("6", "12", "24")
                      for u in ("6", "12", "24") if t != u]
        self.assertAlmostEqual(error["mismatched"], np.sqrt(np.mean(np.square(mismatches))))

    def test_intercept_only_and_sensitivity(self):
        pairs = [(fake(n, det, 20), fake(n, det, 30))
                 for n in (1, 2) for det in (0, 0.4, 0.8, 1.2)]
        for i, (lo, hi) in enumerate(pairs):
            for w in lo["windows"]:
                w["sd"]["20"] *= np.exp(i**2 / 50)
            for w in hi["windows"]:
                w["sd"]["10"] *= np.exp(i**2 / 40)
        report = study.summarize(pairs)
        for case, box, rate in ((report, 1, "20"), (report["lower_cutoff"], 0, "20"),
                                (report["lower_rate"], 1, "10")):
            for label, groups in (("ion_intercepts", 2), ("pooled", 1)):
                squared = []
                model = case[label]
                for j, t in enumerate(("6", "12", "24")):
                    y = np.log([p[box]["windows"][j]["sd"][rate] for p in pairs])
                    errors = [x - np.delete(group, i).mean()
                              for group in np.split(y, groups) for i, x in enumerate(group)]
                    by_t = model["intercept_only"]["loo_log_rmse_by_sd_duration"]
                    self.assertAlmostEqual(by_t[t], np.sqrt(np.mean(np.square(errors))))
                    squared.extend(np.square(errors))
                self.assertAlmostEqual(model["intercept_only"]["loo_log_rmse"],
                                       np.sqrt(np.mean(squared)))
                for key in ("d_component", "d_mixed"):
                    self.assertEqual(set(model[key]["loo_log_rmse"]),
                                     {"matched", "mismatched", "static"})

    def test_atomic_resume_and_integrity(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            path = out / study.filename(1, 0, 20)
            doc = dict(result=fake(1, 0, 20), input_sha256={"k": "sample"})
            study.save(path, doc)
            with self.assertRaises(FileExistsError):
                study.save(path, doc)
            self.assertEqual(list(out.iterdir()), [path])
            self.assertIn("verified", study.trial((1, 0, 20, out, doc["input_sha256"], None)))
            with self.assertRaises(ValueError):
                study.load(path, 1, 0, 20, {"k": "changed"})
            changed = json.loads(path.read_text())
            changed["result"]["sd_inf"] *= 2
            path.write_text(json.dumps(changed))
            with self.assertRaises(ValueError):
                study.load(path, 1, 0, 20, doc["input_sha256"])


if __name__ == "__main__":
    unittest.main()
