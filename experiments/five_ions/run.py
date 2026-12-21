# SPDX-License-Identifier: MIT
"""Receipt-gated five-ion run. Each immutable checkpoint contains eight draws."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS")
for key in THREADS:
    os.environ[key] = "1"

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from budget import ROOT, KHZ, COUNTS
from propagate import propagate

NOTE = "2026-12-21-five-plan"
SIZE = 8
GRID = [(k, b, p) for k in KHZ for b, n in COUNTS.items() for p in range(n // SIZE)]
BOXES = json.loads((ROOT / "results/five_ions/budget.json").read_bytes())["boxes"]


def verify():
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", NOTE],
                   cwd=ROOT, check=True, stdout=sys.stderr)
    return sha256((ROOT / "notes" / (NOTE+".md")).read_bytes()).hexdigest()


def encode(obj):
    return (json.dumps(obj, separators=(",", ":"), allow_nan=False)+"\n").encode()


def save(path, raw):
    """Atomic link in the same directory, never replacing an existing part."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False, suffix=".part") as tmp:
        tmp.write(raw)
    try:
        os.link(tmp.name, path)
    finally:
        os.unlink(tmp.name)


def name(k, box, part):
    return f"n5_{k}_{box}_{part:02}.json"


def indices(part):
    return range(SIZE*part, SIZE*(part+1))


def validate(obj, plan, k, box, part):
    meta = BOXES[box]
    rows = obj["rows"]
    if ((k, box, part) not in GRID or obj["plan"] != plan or obj["cell"] != [5, k, box]
            or obj["part"] != part or obj["cutoffs"] != meta["cutoffs"]
            or [r["draw"] for r in rows] != list(indices(part))
            or obj["rows_sha256"] != sha256(encode(rows)).hexdigest()):
        raise ValueError(f"Incorrect part {name(k, box, part)}")
    for row in rows:
        z, y = np.asarray(row["spin"]), np.asarray(row["overlap"])
        mass, initial = row["mass"], row["initial"]
        if not (z.shape == (981,) and y.shape == (481,)
                and np.isfinite(z).all() and np.isfinite(y).all()
                and abs(mass-meta["mass"]) < 1e-12 and abs(initial-meta["initial"]) < 1e-13
                and abs(z[0]-mass) < 1e-12 and abs(y[0]-initial) < 1e-13
                and np.max(np.abs(z)) <= mass+1e-8 and np.min(y) >= 0 and np.max(y) <= mass**2+1e-8
                and 0 <= row["norm_drift"] <= 1e-8
                and row["matvecs"] == meta["cells"][str(k)]["matvecs_per_draw"]):
            raise ValueError(f"Invalid trajectory in {name(k, box, part)}, draw {row['draw']}")


def task(args):
    k, box, draw = args
    start = time.perf_counter()
    row = propagate(k, box, draw)
    return dict(draw=draw, seconds=time.perf_counter()-start, **row)


def utc():
    return datetime.now(timezone.utc).isoformat()


def execute(folder, plan, revision, workers, dispatch, parts):
    for k, box, part in parts:
        path = folder / name(k, box, part)
        if path.exists():
            validate(json.loads(path.read_bytes()), plan, k, box, part)
            continue
        started = utc()
        clock = time.perf_counter()
        rows = list(dispatch(task, [(k, box, i) for i in indices(part)]))
        obj = dict(plan=plan, revision=revision, cell=[5, k, box], part=part,
                   cutoffs=BOXES[box]["cutoffs"], started_utc=started, ended_utc=utc(),
                   elapsed_s=time.perf_counter()-clock, workers=workers, threads=1,
                   python=platform.python_version(), system=platform.system(),
                   machine=platform.machine(), numpy=np.__version__, scipy=scipy.__version__,
                   rows_sha256=sha256(encode(rows)).hexdigest(), rows=rows)
        validate(obj, plan, k, box, part)
        raw = encode(obj)
        save(path, raw)
        print(path.name, sha256(raw).hexdigest(), round(obj["elapsed_s"], 1), flush=True)


def combine(folder, plan):
    expected = {name(*cell) for cell in GRID}
    if {str(p.relative_to(folder)) for p in folder.rglob("*.json")} != expected:
        raise ValueError("Expected exactly the complete set of JSON parts")
    data = {k: {b: [] for b in COUNTS} for k in KHZ}
    digests = {}
    for k, box, part in GRID:
        file = name(k, box, part)
        raw = (folder / file).read_bytes()
        obj = json.loads(raw)
        validate(obj, plan, k, box, part)
        data[k][box].extend(obj["rows"])
        digests[file] = sha256(raw).hexdigest()
    from score import score_grid
    return dict(plan=plan, parts=digests, score=score_grid(data))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    for mode in ("all", "cell", "score"):
        sub = modes.add_parser(mode)
        sub.add_argument("folder", type=Path)
        if mode == "cell":
            sub.add_argument("khz", type=int, choices=KHZ)
            sub.add_argument("box", choices=COUNTS)
            sub.add_argument("--part", type=int)
        if mode != "score":
            sub.add_argument("--workers", type=int, choices=range(1, SIZE+1), default=1)
    args = parser.parse_args()
    plan = verify()
    if args.mode == "score":
        print(json.dumps(combine(args.folder, plan), allow_nan=False, indent=1))
        return
    parts = GRID
    if args.mode == "cell":
        parts = [(k,b,p) for k,b,p in GRID if (k,b) == (args.khz,args.box)
                 and args.part in (None,p)]
        if not parts:
            parser.error("Part index out of range for this box")
    revision = subprocess.check_output(["git", "rev-parse", "--short=12", "HEAD"],
                                       cwd=ROOT, text=True).strip()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        execute(args.folder, plan, revision, args.workers, pool.map, parts)


if __name__ == "__main__":
    main()
