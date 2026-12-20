# SPDX-License-Identifier: MIT
"""Historical inputs, exact thermal sums and synthetic forecasts only."""

import json
from math import isclose, prod
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import forecast as f
import score as s


def compare(a, b):
    if isinstance(a, dict):
        assert a.keys() == b.keys()
        for k in a:
            compare(a[k], b[k])
    elif isinstance(a, list):
        for x, y in zip(a, b, strict=True):
            compare(x, y)
    elif isinstance(a, float):
        assert isclose(a, b, rel_tol=1e-11, abs_tol=1e-13), (a, b)
    else:
        assert a == b


class Check(unittest.TestCase):
    def test_record(self):
        z = json.loads((f.OUT / "frozen.json").read_bytes())
        compare(z, f.freeze())
        self.assertEqual(len(z["records"]), 56)
        self.assertEqual(len(z["forecasts"]), 40)
        self.assertAlmostEqual(z["training"]["4"]["prep"]["B_box"], 61.584836, places=5)
        self.assertAlmostEqual(z["training"]["4"]["prep"]["B_full"], 64.8)
        self.assertAlmostEqual(z["five"]["B_full"], 180.6336)
        self.assertEqual(z["models"]["inf"]["both"]["n"], 45)
        for t in f.TIMES:
            item = z["five"][t]
            self.assertTrue(item["D_range"][0] < item["D_centre"] < item["D_range"][1])
        for r in z["forecasts"]:
            if r["arm"] == "swap2":
                self.assertEqual(r["B_ratio"], 1)
            for t in f.TIMES:
                g = z["models"][t]["both"]["g"]
                self.assertAlmostEqual(r[t]["C"] * r[t]["G0"] ** (-g), r[t]["fixed_gain_sd"])

    def test_thermal(self):
        values = [0.4, 0.8]
        probs = [
            prod((m / (m + 1)) ** i / (m + 1) for i, m in zip(pair, values))
            for pair in [(a, b) for a in range(5) for b in range(5)]
        ]
        p = f.thermal(values, 4)
        self.assertAlmostEqual(sum(probs), p["mass"])
        self.assertAlmostEqual(sum(v * v for v in probs), p["purity"])
        self.assertAlmostEqual(p["B_box"], p["B"] * p["mass"] ** 2)

    def test_synthetic_scoring(self):
        # Entirely fictitious settings, with a known log response.
        arms = (*f.PRIMARY, "swap2")
        example = {"s0": 0.1, "G0": 2.0}
        cases = [dict(arm=a, kHz=1, B_ratio=2.0, **{t: example for t in f.TIMES}) for a in arms]
        models = {k: {"b": 0.0, "g": 0.0} for k in ("B_only", "G_only", "tied", "without_four")}
        models["both"] = {"b": 1.0, "g": 0.5}
        z = dict(
            arms={a: {"purity": 0.4} for a in arms}, forecasts=cases, models={t: models for t in f.TIMES}
        )

        def records(x):
            return [dict(arm=a, kHz=1, **{t: x for t in f.TIMES}) for a in arms]

        q = records(0.05)
        lock = s.lock(z, q)
        y = records(0.025)
        y[-1]["12"] = 0.5
        a = s.score(z, lock, y)
        for t in f.TIMES:
            self.assertTrue(a[t]["criterion_met"])
            self.assertAlmostEqual(a[t]["errors"]["primary"]["both"]["rmse"], 0.0)
        self.assertFalse(s.score(z, lock, records(0.1))["inf"]["criterion_met"])
        for bad in (q[:-1], q + [q[0]], records(0.5), records(0.0), records(float("nan"))):
            with self.assertRaises(ValueError):
                s.lock(z, bad)


if __name__ == "__main__":
    unittest.main()
