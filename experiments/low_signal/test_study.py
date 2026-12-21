# SPDX-License-Identifier: MIT
"""Deterministic fixtures, prior records and a four-level toy. No phase batches."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run
import dynamics as dyn
import operators
import spin


def fixture():
    wave = np.linspace(-1, 1, 81)
    ed = (np.arange(6)[:, None]+1)*wave/10
    residual = ((np.arange(16)-7.5)[None, :, None] * wave / 100
                * (np.arange(6)[:, None, None]+1))
    return ed[:, None, :]+residual, ed


class StudyTests(unittest.TestCase):
    def test_paired_deletions(self):
        paths, ed = fixture()
        measured = spin.measure(paths, ed, 4)
        def brute(x):
            return np.mean([np.cov(a, b, ddof=1)[0, 1]
                            for i, a in enumerate(x) for b in x[:i]])
        delta = lambda x: brute(x[-1]) - brute(x[0])
        deletes = [delta(np.delete(paths, k, axis=1)) for k in range(16)]
        expected = [ed[-1].var(ddof=1)-ed[0].var(ddof=1), delta(paths),
                    np.std(deletes, ddof=1)*15/4, delta(ed[:, None].repeat(2, axis=1))]
        np.testing.assert_allclose(measured["physical/D45"], expected, atol=1e-14)
        self.assertEqual(measured["weak/V45"][0], .03**2)
        self.assertLess(measured["zero/V45"][1], 0)
        self.assertEqual(spin.measure(paths, ed, 2)["null/D21"][0], 0.)

    def test_phase_lattice(self):
        grid = np.arange(2*4*3*8).reshape(2, 4, 3, 8)
        x = dyn.restrict(grid, (2, 2, 2))
        np.testing.assert_array_equal(x[6], grid[1, 1, 0])
        self.assertFalse(np.array_equal(x, grid.reshape(-1, 8)[:8]))
        with self.assertRaises(ValueError):
            dyn.restrict(grid, (2, 5, 2))

        with patch.object(np.random, "Generator") as gen:
            gen.return_value.random.return_value = np.moveaxis(grid / grid.size, -1, 0)
            lo, hi = dyn.common_phases(3, 0, 0, 0, 8, [(2, 2, 2), (2, 4, 3)])
            np.testing.assert_array_equal(lo, hi.reshape(2, 4, 3, 8)[:, :2, :2].reshape(8, 8))

    def test_archive(self):
        for d in dyn.DETUNINGS:
            for n in (2, 4):
                z, box = dyn.archive(n, d)
                for a, window in zip(spin.STARTS, z, strict=True):
                    np.testing.assert_array_equal(window, box["trace"][(a-1)*40:(a+3)*40+1:2])
                self.assertEqual(z[-1, -1], box["trace"][-1])
        np.testing.assert_array_equal(dyn.STEPS[dyn.INDEX], dyn.INDICES)

    def test_matched_propagation(self):
        # Fictional four-level system. Deterministic phase pair independent of all study streams.
        model = dyn.Model.__new__(dyn.Model)
        model.model = dyn.RealFactors([.3], [.2], .8, [1], wz=.12)
        h = model.model.apply(np.eye(4, dtype=complex).reshape(2, 2, 4)).reshape(4, 4).real
        e, v = np.linalg.eigh(h)
        model.up = v[:2].copy()
        model.w = np.array([.5, .25])
        model.rootw = np.sqrt(model.w)[:, None]
        model.initial = model.w @ model.w
        model.ops = operators.operators(e, model.up, model.w, .8)
        model.exact = {k: operators.moments(v) for k, v in model.ops.items()}
        model.lag = np.exp((-2j*np.pi/.8)*np.outer(dyn.LAGS, e))
        model.waves = np.exp((-2j*np.pi/.8)*np.outer(dyn.STEPS/20, e))
        model.truth = None
        _, q, audit = model.evaluate(np.array([[1.], [1j]]), np.array([[1j], [-1j]]), True)
        self.assertEqual(q.shape, (4, 1))
        self.assertLess(max(audit.values()), 1e-9)

        model.n, model.truth = 2, fixture()[1]
        z = np.tile([[1.], [1j]], (1, 16))
        record, q, _ = model.evaluate(z, z)
        self.assertIn("physical/D45", record)
        self.assertEqual(q.shape, (4, 16))
        # Exercise the command's write/resume path with the same toy and no phase sampling.
        with tempfile.TemporaryDirectory() as td, patch.object(run, "PARTS", 1), \
                patch.object(run, "size", return_value=(1, 16)), \
                patch.object(dyn, "Model", return_value=model) as build, \
                patch.object(dyn, "phases", return_value=z), patch("builtins.print"):
            folder = Path(td)
            run.execute(folder, "toy", 2, 57)
            run.execute(folder, "toy", 2, 57)
            self.assertEqual(build.call_count, 1)
            part, _ = run.load(run.part_path(folder, 2, 57, 0), "toy", 2, 57, 0)
            self.assertEqual(part["spin"], [record])
            np.testing.assert_array_equal(part["purity"], q[None])

    def test_complete_replay_and_refusals(self):
        # Two identical synthetic records per cell. Exercise I/O without invoking any RNG.
        with tempfile.TemporaryDirectory() as td, patch.object(run, "PARTS", 2), \
                patch.object(run, "size", return_value=(2, 16)):
            folder = Path(td)
            audit = {k: 0. for k in ("norm", "spin_max_abs", "lag_X_over_initial",
                                     "lag_Y_over_initial", "integrated_over_initial")}
            for n, d in run.GRID:
                for i in range(2):
                    row = dict(cell=[n, d], plan="toy", part=i, batches=[i],
                               spin=[] if d==700 else [spin.measure(*fixture(), n)],
                               audit=audit if not i else None, initial=.5,
                               exact={k: [.2,.0001] for k in ("continuous", "20", "40")},
                               purity=[[[.19, .21]*8]*4])
                    path = run.part_path(folder, n, d, i)
                    run.save(path, row)
            score = run.combine(folder, "toy")
            self.assertFalse(score["positive_signal_passed"])
            self.assertEqual(score["spin"][4]["pooled"]["zero/V45"]["estimate_negative"]["count"], 10)
            run.encode(score)
            with self.assertRaises(ValueError):
                run.combine(folder, "different")
            with self.assertRaises(FileExistsError):
                run.save(path, row)
            path.unlink()
            with self.assertRaises(FileNotFoundError):
                run.combine(folder, "toy")


if __name__ == "__main__":
    unittest.main()
