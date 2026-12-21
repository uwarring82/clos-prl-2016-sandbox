# SPDX-License-Identifier: MIT
"""Receipt-gated phase benchmark. Use an empty output directory, or resume in place."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import dynamics as dyn
import purity
import spin

ROOT = dyn.ROOT
NOTE = "2026-12-21-low-signal-plan"
GRID = [(n, d) for n in (2, 4) for d in dyn.DETUNINGS] + [(2, 700), (3, 700)]
PARTS = 10


def size(d):
    return (2000, 64) if d == 700 else (200, spin.DRAWS)


def verify():
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", NOTE],
                   cwd=ROOT, check=True, stdout=sys.stderr)
    return sha256((ROOT / "notes" / (NOTE+".md")).read_bytes()).hexdigest()


def encode(obj):
    return (json.dumps(obj, separators=(",", ":"), allow_nan=False)+"\n").encode()


def save(file, obj):
    """Atomic no-clobber publication in the output directory."""
    file.parent.mkdir(exist_ok=True, parents=True)
    tmp = file.with_suffix(f".{os.getpid()}.part")
    tmp.write_bytes(encode(obj))
    try:
        os.link(tmp, file)
    finally:
        tmp.unlink()


def part_path(folder, n, d, part):
    return folder / f"n{n}_{d}" / f"part{part:02}.json"


def bounds(d, part):
    length = size(d)[0] // PARTS
    return range(length*part, length*(part+1))


def load(path, protocol, n, d, part):
    raw = path.read_bytes()
    obj = json.loads(raw)
    indices = bounds(d, part)
    if (obj["plan"] != protocol or obj["cell"] != [n, d] or obj["part"] != part or
            obj["batches"] != list(indices) or len(obj["spin"]) != (0 if d == 700 else len(indices)) or
            np.shape(obj["purity"]) != (len(indices), 4, size(d)[1])):
        raise ValueError(f"Incorrect record {path}")
    if part == 0:
        audit = obj["audit"]
        if (set(audit) != {"norm", "spin_max_abs", "lag_X_over_initial", "lag_Y_over_initial",
                           "integrated_over_initial"} or
                not all(0 <= v <= 1e-8 for v in audit.values())):
            raise ValueError("Invalid propagation control")
    return obj, sha256(raw).hexdigest()


def execute(folder, protocol, n, d):
    if (n, d) not in GRID:
        raise ValueError("Unregistered setting")
    rev = subprocess.check_output(["git", "rev-parse", "--short=12", "HEAD"], cwd=ROOT, text=True).strip()
    model = None
    for part in range(PARTS):
        path = part_path(folder, n, d, part)
        if path.exists():
            load(path, protocol, n, d, part)
            continue
        started = datetime.now(timezone.utc).isoformat()
        clock = time.perf_counter()
        if model is None:
            model = dyn.Model(n, d)
        lattice = model.model.q
        indices = bounds(d, part)
        rows, mixed, audit = [], [], None
        for batch in indices:
            u, v = [dyn.phases(n, d, batch, role, size(d)[1], lattice, lattice) for role in (0, 1)]
            row, q, check = model.evaluate(u, v, check=(batch == 0))
            if batch == 0:
                audit = check
            if row:
                rows.append(row)
            mixed.append(q.tolist())
        record = dict(plan=protocol, revision=rev, cell=[n, d], part=part, batches=list(indices),
                      audit=audit, spin=rows, purity=mixed, exact=model.exact, initial=model.initial,
                      started_utc=started, elapsed_s=time.perf_counter()-clock, python=platform.python_version(),
                      system=platform.system(), machine=platform.machine(), numpy=np.__version__, scipy=scipy.__version__,
                      threads={k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")})
        save(path, record)
        print(path.name, n, d, sha256(path.read_bytes()).hexdigest(), round(record["elapsed_s"], 1), flush=True)


def combine(folder, protocol):
    digests, controls, mixed = {}, {}, {}
    observations = {2: {}, 4: {}}
    for n, d in GRID:
        name = f"n{n}_{d}"
        rows, values = [], []
        for part in range(PARTS):
            path = part_path(folder, n, d, part)
            obj, digests[path.relative_to(folder).as_posix()] = load(path, protocol, n, d, part)
            if part == 0:
                exact, initial = obj["exact"], obj["initial"]
                controls[name] = obj["audit"]
            for key in ("continuous", "20", "40"):
                np.testing.assert_allclose(obj["exact"][key], exact[key], rtol=1e-9, atol=1e-15)
            np.testing.assert_allclose(obj["initial"], initial, rtol=1e-12, atol=0)
            rows.extend(obj["spin"])
            values.extend(obj["purity"])
        if d != 700:
            observations[n][d] = rows
        mixed[name] = purity.score(*np.asarray(values).transpose(1, 0, 2), exact, initial)
    stats = {n: spin.score(cells, n) for n, cells in observations.items()}
    checks = dict(physical_and_weak=stats[4]["passed"], null=stats[2]["passed"],
                  purity_2=mixed["n2_700"]["passed"], purity_3=mixed["n3_700"]["passed"])
    return dict(plan=protocol, parts=digests, audit=controls, spin=stats, purity=mixed,
                checks=checks, positive_signal_passed=all(checks.values()),
                zero_boundary_passed=stats[4]["zero_boundary_passed"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("task", choices=["all", "cell", "score"])
    parser.add_argument("folder", type=Path)
    parser.add_argument("setting", nargs="*", type=int, help="N and positive kHz for cell")
    args = parser.parse_args()
    if args.task == "cell" and tuple(args.setting) not in GRID:
        parser.error("cell requires one registered N and detuning in kHz")
    if args.task != "cell" and args.setting:
        parser.error("only cell takes a setting")
    protocol = verify()
    if args.task == "cell":
        execute(args.folder, protocol, *args.setting)
        return
    if args.task == "all":
        for n, d in GRID:
            execute(args.folder, protocol, n, d)
    result = combine(args.folder, protocol)
    # Scoring also works on a read-only archive. Never overwrite records.
    if args.task == "score":
        print(json.dumps(result, indent=1, allow_nan=False))
    else:
        path = args.folder / "score.json"
        if path.exists():
            if path.read_bytes() != encode(result):
                raise ValueError("Existing score differs. Use score to inspect the replay.")
        else:
            save(path, result)
        print(path, result["checks"], "zero boundary", result["zero_boundary_passed"])


if __name__ == "__main__":
    main()
