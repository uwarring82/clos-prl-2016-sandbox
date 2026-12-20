# SPDX-License-Identifier: MIT
"""Fixed four-ion return study. The run command requires the verified DFN plan."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLAN = "2026-12-20-fig4-return-plan"
BASE = "results/fig4time/score.json"
INPUTS = (f"notes/{PLAN}.md", "experiments/fig4return/return_ed.py",
          "experiments/fig4return/study.py", "experiments/fig4time/fig4_ed.py",
          "numerics/chain.py", "numerics/clos_ed.py", "bench/methods/propagators.py", BASE)
DETS = (0., .20, .50, .70, .80, 1., 1.20, 1.40, 1.60)
TIMES = ("6", "12", "24", "inf")
KINDS = ("component", "mixed")
LIMIT = .005


def filename(det, nc):
    return f"n4_det{det:.2f}_nc{nc}.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs():
    hashes = {p: digest(ROOT / p) for p in INPUTS}
    if hashes[BASE] != "51fc5e007fc46cf9b174135d17043cabd8820844571840f612e8621ade3cddd8":
        raise ValueError("Unexpected baseline")
    return hashes


def archived(det, nc):
    p = ROOT / "results/fig4time/runs" / filename(det, nc)
    if digest(p) != json.loads((ROOT / BASE).read_bytes())["records"][p.name]:
        raise ValueError(p)
    r = json.loads(p.read_bytes())["result"]
    if (r["n"], r["detuning_MHz"], r["nc"]) != (4, det, nc):
        raise ValueError(p)
    values = {str(w["length"]): {k: w["d_"+k] for k in KINDS} for w in r["windows"]}
    values["inf"] = {k: r[f"d_{k}_inf"] for k in KINDS}
    return p, dict(native=values, retained=r["retained"])


def run(det, nc, out):
    # Every execution, including a retry on another machine, verifies the
    # published query, note, input manifest and receipt before building H.
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", PLAN], check=True)
    hashes = inputs()
    for baseline in (5, 6):
        archived(det, baseline)
    path = out / filename(det, nc)
    out.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise FileExistsError(path)
    try:
        revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT,
                                           text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        revision = None
    sys.path.insert(0, str(HERE))
    import numpy as np
    import scipy
    from return_ed import solve
    started, then = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    result = solve(nc, det)
    elapsed = time.perf_counter()-then
    doc = dict(revision=revision, started_utc=started, elapsed_s=elapsed,
               peak_rss_linux_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
               if sys.platform == "linux" else None,
               runner=os.environ.get("GITHUB_RUN_ID"), python=platform.python_version(),
               numpy=np.__version__, scipy=scipy.__version__, system=platform.system(),
               machine=platform.machine(), threads={k: os.environ.get(k) for k in
               ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")},
               input_sha256=hashes, result=result)
    data = json.dumps(doc, allow_nan=False, indent=1) + "\n"
    with path.open("x", encoding="utf-8") as f:
        f.write(data)
    print(path.name, digest(path), f"{elapsed:.2f} s")


def compare(det, nc, duration, kind, low, high, previous):
    a = low["native"][duration][kind]
    b = high["native"][duration][kind]
    diff = (b-a)/b
    passed = abs(diff) <= LIMIT
    c2 = (low["retained"]/high["retained"])**2
    evolution = ensemble = None
    if nc > 6:
        bridge = high["restricted"][duration][kind]
        evolution = (bridge-a)/b
        ensemble = (b-bridge)/b
    return {"detuning_MHz": det, "nc": nc, "duration": duration, "kind": kind,
            "low": a, "high": b, "change": diff, "pass": passed, "evolution": evolution,
            "ensemble": ensemble, "norm_only": 1-c2 if kind == "mixed" else None,
            "raw_ratio_minus_one": c2*b/a-1 if kind == "mixed" else None,
            "stable": (previous and passed) if nc == 8 else None}


def score():
    hashes = inputs()
    rows, files = [], {}
    for det in DETS:
        boxes = {}
        for nc in (5, 6, 7, 8):
            if nc <= 6:
                path, r = archived(det, nc)
            else:
                path = ROOT / "results/fig4return/runs" / filename(det, nc)
                doc = json.loads(path.read_bytes())
                r = doc["result"]
                if doc["input_sha256"] != hashes or (r["n"], r["detuning_MHz"], r["nc"]) != (4, det, nc):
                    raise ValueError(path)
            boxes[nc] = r
            files[path.relative_to(ROOT).as_posix()] = digest(path)
        previous = {}
        for nc in (6, 7, 8):
            for t in TIMES:
                for kind in KINDS:
                    row = compare(det, nc, t, kind, boxes[nc-1], boxes[nc], previous.get((t, kind)))
                    previous[t, kind] = row["pass"]
                    rows.append(row)
    summary = []
    for nc in (6, 7, 8):
        for t in TIMES:
            for k in KINDS:
                points = [r for r in rows if (r["nc"], r["duration"], r["kind"]) == (nc, t, k)]
                summary.append(dict(nc=nc, duration=t, kind=k, passed=sum(r["pass"] for r in points),
                                    max_abs=max(abs(r["change"]) for r in points),
                                    stable=sum(r["stable"] for r in points) if nc == 8 else None))
    return dict(files=files, limit=LIMIT, rows=rows, summary=summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    new = commands.add_parser("run")
    new.add_argument("detuning", type=float, choices=DETS)
    new.add_argument("nc", type=int, choices=(7, 8))
    new.add_argument("out", type=Path)
    commands.add_parser("score")
    args = parser.parse_args()
    if args.action == "run":
        run(args.detuning, args.nc, args.out)
    else:
        print(json.dumps(score(), indent=1, allow_nan=False))


if __name__ == "__main__":
    main()
