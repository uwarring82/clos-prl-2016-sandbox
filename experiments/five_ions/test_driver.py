# SPDX-License-Identifier: MIT
"""Receipt, checkpoint, validation and scheduling tests with fabricated traces."""
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run


def fake(k, box, draw):
    meta = run.BOXES[box]
    return dict(spin=[meta["mass"]]+[draw/100 for _ in range(980)],
                overlap=[meta["initial"]]*481, mass=meta["mass"], initial=meta["initial"],
                norm_drift=0., matvecs=meta["cells"][str(k)]["matvecs_per_draw"])


class Driver(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.compute = self.enterContext(patch.object(run, "propagate", side_effect=fake))
        self.enterContext(patch.object(sys, "stdout", io.StringIO()))
        self.cell = (200, "main", 7)
        self.path = self.folder / run.name(*self.cell)

    def execute(self):
        run.execute(self.folder, "plan", "revision", 1, map, [self.cell])

    def test_schedule(self):
        self.assertEqual(len(set(run.GRID)), 84)
        for k in (200, 300, 600, 900, 1200, 1400, 1600):
            for box, count in (("main", 64), ("low", 16), ("bridge", 16)):
                self.assertEqual([i for d,b,p in run.GRID if (d,b) == (k,box)
                                  for i in run.indices(p)], list(range(count)))

    def test_guard(self):
        for command in ("all", "score"):
            with patch.object(sys, "argv", ["run.py", command, str(self.folder)]), \
                    patch.object(run.subprocess, "run", side_effect=RuntimeError("receipt")):
                with self.assertRaisesRegex(RuntimeError, "receipt"):
                    run.main()
        self.compute.assert_not_called()

    def test_resume_and_score(self):
        self.execute()
        self.execute()
        self.assertEqual(self.compute.call_count, 8)
        with self.assertRaises(FileExistsError):
            run.save(self.path, b"wrong")
        with self.assertRaises(ValueError):
            run.combine(self.folder, "plan")
        with patch.object(run, "GRID", [self.cell]), patch.dict(sys.modules, score=Mock()) as modules:
            out = run.combine(self.folder, "plan")
            data = modules["score"].score_grid.call_args.args[0]
            self.assertEqual([r["draw"] for r in data[200]["main"]], list(range(56,64)))
            self.assertEqual(out["parts"][self.path.name], run.sha256(self.path.read_bytes()).hexdigest())
            run.save(self.folder / "extra.json", b"{}")
            with self.assertRaises(ValueError):
                run.combine(self.folder, "plan")

    def test_resume_rejects_changes(self):
        self.execute()
        raw = self.path.read_bytes()
        for field in ("plan", "part", "cell", "cutoffs", "rows_sha256"):
            obj = json.loads(raw)
            obj[field] = None
            self.path.write_bytes(run.encode(obj))
            with self.assertRaises(ValueError):
                self.execute()
        for field, value in (("draw", 0), ("norm_drift", 1e-6), ("matvecs", 1), ("initial", .1),
                             ("mass", 1), ("spin", [0.]*981), ("overlap", [0.]*481)):
            obj = json.loads(raw)
            obj["rows"][0][field] = value
            obj["rows_sha256"] = run.sha256(run.encode(obj["rows"])).hexdigest()
            with self.assertRaises(ValueError):
                run.validate(obj, "plan", *self.cell)
        self.assertEqual(self.compute.call_count, 8)

    def test_invalid_result_never_published(self):
        self.compute.side_effect = lambda *a: dict(fake(*a), spin=[float("nan")]*981)
        with self.assertRaises(ValueError):
            self.execute()
        self.assertFalse(self.path.exists())


if __name__ == "__main__":
    unittest.main()
