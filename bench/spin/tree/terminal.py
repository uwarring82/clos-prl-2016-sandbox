# SPDX-License-Identifier: MIT
"""Run or summarize diagnostics only if a completed rank sweep remains unresolved."""
import argparse
import hashlib
from pathlib import Path
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check1
from check import HERE, ROOT, errors, read


def specs(n, sign):
    if n == 3 and sign != "zero":
        raise ValueError("the three-ion test is on resonance")
    for count in (2, 3):
        report, _ = check1.verify(count)
        if report != read(HERE / f"report{count}.json"):
            raise ValueError(f"stage-1 report {count} missing or stale")
        for entry in report["settings"].values():
            if entry["status"] == "incomplete" and not (
                    entry.get("initial_caps") == list(check1.CAPS)
                    and entry["comparisons"]["cap"]["max_abs"] > 0.001):
                raise ValueError("both primary sweeps must finish first")
    ref, pins = check1.check_inputs(n)
    cuts = check1.BASE[n]

    def name(cap, dims=cuts, div=2, shape="primary"):
        return f"n{n}_{sign}_{shape}_{cap}_{'-'.join(map(str,dims))}_{div}"

    paths = [HERE / f"runs{n}" / f"{name(rank)}.json" for rank in (64,48)]
    last, prev = map(read, paths)
    gap = errors(last["z"], prev["z"], ref["x"])["max_abs"]
    if gap <= 0.001:
        raise ValueError("no diagnostic for a resolved rank increment")
    inputs = paths + [HERE / f for f in ("terminal.jl","terminal.py","terminal-protocol.md")]
    pins.update({p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
                 for p in inputs})
    ids = {"step":name(64,div=1), "cutoff":name(64,tuple(c-2 for c in cuts))}
    if n==3:
        ids["shape"] = name(64,shape="frequency")
    return ref, last, gap, pins, ids


def summarize(n, sign):
    ref, baseline, gap, pins, ids = specs(n, sign)
    result = dict(N=n, sign=sign, status="rank unresolved", primary_id=baseline["id"],
                  primary_vs_ed=errors(baseline["z"],ref[sign],ref["x"]),
                  rank_change=gap, controls={})
    for control, name in ids.items():
        path = HERE / f"diagnostics{n}" / f"{name}.json"
        if not path.exists():
            result["controls"][control] = {"status":"unavailable"}
            continue
        row = read(path)
        check1.check_row(name,row,n,ref,pins)
        if (row["status"] != "diagnostic" or row["baseline"] != baseline["id"] or
                row["last_rank_change"] != gap or row["control"] != control):
            raise ValueError(f"wrong diagnostic metadata for {name}")
        result["controls"][control] = dict(
            id=name, status="diagnostic", seconds=row["seconds"], peak_MiB=row["peak_process_MiB"],
            vs_primary=errors(row["z"], baseline["z"], ref["x"]),
            vs_ed=errors(row["z"], ref[sign], ref["x"]))
    return result


def launch(n, sign, controls):
    _, _, _, _, ids = specs(n,sign)
    if any(c not in ids for c in controls) or len(set(controls)) != len(controls):
        raise ValueError("unplanned or duplicated diagnostic")
    args = ["julia", "--threads=1", "--startup-file=no", "--pkgimages=no", "-O1",
            f"--project={HERE}", str(HERE / "terminal.jl"), str(n), sign, *controls]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", JULIA_NUM_THREADS="1", GKSwstype="100")
    env["TREE_START"] = str(time.time())
    subprocess.run(args,cwd=HERE,env=env,check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=[2,3])
    p.add_argument("sign", choices=["zero","plus","minus"])
    p.add_argument("--run", nargs="+", choices=["step","cutoff","shape"])
    p.add_argument("--save", action="store_true")
    args = p.parse_args()
    if args.run:
        launch(args.n,args.sign,args.run)
    text = json.dumps(summarize(args.n,args.sign),indent=1,allow_nan=False)
    if args.save:
        (HERE / f"terminal{args.n}_{args.sign}.json").write_text(text+"\n")
    print(text)
