"""Run from the root with OPENBLAS_NUM_THREADS=1 python -I explorer/test_reference.py."""

import json
from pathlib import Path
import subprocess
import sys
import unittest

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from reference import reference
from presets import preset
import clos_ed


TWO = dict(N=2, nc=5, drive=0.95, det=0.0, omega=[0.707, 1.22456],
           eta=[0.38, 0.28], nbar=[0.3, 1.0], cycles=13, steps=261, spin=1)
ONE = dict(TWO, N=1, nc=10, drive=0.73, omega=[0.724], eta=[0.54], nbar=[0.8])
THREE = dict(TWO, N=3, nc=3, drive=1.28, det=0.41, omega=[0.71, 1.23, 1.709],
             eta=[0.31, -0.29, 0.14], nbar=[0.1, 0.5, 0.8], spin=-1)


def browser_values(config, indices):
    run = subprocess.run(
        ["node", str(HERE / "compute.js"), *map(str, indices)],
        input=json.dumps(config), capture_output=True, text=True, timeout=120)
    if run.returncode:
        raise AssertionError(run.stderr)
    return json.loads(run.stdout)


class ReferenceTests(unittest.TestCase):
    def test_preset_samples(self):
        indices = [20, 60, 130, 260]
        for n in (1, 2, 3):
            with self.subTest(n=n):
                config = preset(n)
                data = json.loads((HERE / f"preset{n}.json").read_text(encoding="utf-8"))
                for f, extra in zip(data["frames"], json.loads((HERE / f"entanglement{n}.json").read_text()), strict=True):
                    f.update(extra)
                self.assertEqual(config, data["config"])
                self.assertEqual(len(data["frames"]), config["steps"])
                expected = reference(config, indices, with_entanglement=True)
                for key in ("deff", "retained"):
                    self.assertAlmostEqual(expected[key], data[key], delta=1e-8)
                for i, sample in zip(indices, expected["frames"], strict=True):
                    for key in ("t", "z", "mi", "total", "curr", "ln", "lnAll", "ef"):
                        np.testing.assert_allclose(data["frames"][i][key], sample[key],
                                                   atol=1e-8, rtol=0)

    def test_pinned_spin(self):
        frames = reference(TWO, [0, 7, 37, 260])["frames"]
        w = np.array(TWO["omega"])
        expected, _ = clos_ed.evolve(
            2, TWO["nc"], w, 1.0, TWO["drive"], 0, TWO["nbar"],
            [f["t"] for f in frames], weights=TWO["eta"] * np.sqrt(w / w[0]))
        np.testing.assert_allclose([f["z"] for f in frames], expected, atol=1e-11, rtol=0)

    def test_carrier_only(self):
        for spin in (-1, 1):
            config = dict(TWO, spin=spin, eta=[0, 0])
            result = reference(config, [0, 3, 12, 157])
            self.assertAlmostEqual(result["deff"], 2, places=10)
            for frame in result["frames"]:
                phase = 2 * np.pi * config["drive"] * frame["t"]
                self.assertAlmostEqual(frame["z"], spin * np.cos(phase), places=11)
                slope = -spin * np.pi * config["drive"] * np.sin(phase)
                np.testing.assert_allclose(frame["curr"], [slope, 0, 0, 0], atol=1e-11, rtol=0)
                np.testing.assert_allclose(frame["mi"] + [frame["total"]], 0, atol=1e-11)

    def test_spectator(self):
        indices = [0, 4, 17, 72]
        two = reference(dict(TWO, eta=[0.38, 0]), indices)
        one = reference(dict(TWO, N=1, omega=[0.707], eta=[0.38], nbar=[0.3]), indices)
        for a, b in zip(two["frames"], one["frames"], strict=True):
            self.assertAlmostEqual(a["z"], b["z"], places=11)
            self.assertAlmostEqual(a["total"], b["total"], places=11)
            np.testing.assert_allclose(a["curr"], b["curr"] + [0, 0], atol=1e-11, rtol=0)
            np.testing.assert_allclose(a["mi"], b["mi"] + [0, 0], atol=1e-11, rtol=0)


class BrowserTests(unittest.TestCase):
    def test_full_cutoff(self):
        # A thermal state at N=2, nc=20 gives the dense entropy solver
        # a cluster of eigenvalues near zero. Exercise the live calculation
        # at each preset cutoff, even though the UI normally uses its cache.
        for n in (1, 2, 3):
            with self.subTest(n=n):
                data = json.loads((HERE / f"preset{n}.json").read_text(encoding="utf-8"))
                data["frames"][20].update(json.loads((HERE / f"entanglement{n}.json").read_text())[20])
                live = browser_values(data["config"], [20])
                for key in ("deff", "retained"):
                    self.assertAlmostEqual(live[key], data[key], delta=1e-8)
                for key in ("t", "z", "mi", "total", "curr", "ln", "lnAll", "ef"):
                    np.testing.assert_allclose(live["frames"][0][key], data["frames"][20][key],
                                               atol=1e-8, rtol=0)

    def test_cross_solver(self):
        for config in (ONE, TWO, THREE, dict(TWO, det=-0.65, eta=[0.38, 0]),
                       dict(ONE, det=0.35, nbar=[0], spin=-1)):
            with self.subTest(config=config):
                indices = [0, 1, 4, 71, 159, 260]
                expected = reference(config, indices, with_entanglement=True)
                actual = browser_values(config, indices)
                for key in ("deff", "retained"):
                    self.assertAlmostEqual(actual[key], expected[key], delta=1e-8)
                for left, right in zip(actual["frames"], expected["frames"], strict=True):
                    for key in ("t", "z", "mi", "total", "curr", "ln", "lnAll", "ef"):
                        np.testing.assert_allclose(
                            left[key], right[key], atol=1e-8, rtol=0,
                            err_msg=f"{key} at {right['t']} us")


if __name__ == "__main__":
    unittest.main()
