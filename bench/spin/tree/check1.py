# SPDX-License-Identifier: MIT
"""Audit Julia stage 1. Incomplete sweeps cannot pass."""
import argparse
import hashlib
import json
from math import isclose, isfinite, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import HERE, ROOT, errors, read

CAPS = (10, 16, 24, 32, 40, 48, 64)
BASE = {2: (13, 18), 3: (14, 17, 15)}
STEPS = (0.10, 0.05, 0.025, 0.0125)
PLAN = "notes/2026-12-19-spin-benchmark-plan.md"
FROZEN = "494599efbd8c3a35e3d719e046c92b7ab1b538dc186ff454cedc493e69e5e3dc"
FILES = ("stage1-protocol.md", "Project.toml", "Manifest.toml", "stage1.jl",
         "stage0.jl", "launch1.py", "report.json", "check.py")


def load_rows(n):
    return {p.stem: read(p) for p in sorted((HERE / f"runs{n}").glob("*.json"))}


def check_inputs(n):
    path = f"bench/spin/reference/n{n}.json"
    names = [PLAN, path] + [f"bench/spin/tree/{f}" for f in FILES]
    pins = {f: hashlib.sha256((ROOT / f).read_bytes()).hexdigest() for f in names}
    if pins[PLAN] != FROZEN or not read(HERE / "report.json")["pass_stage0"]:
        raise ValueError("unverified protocol or stage 0")
    ref = read(ROOT / path)
    signs = {"zero": 0.0, "plus": 0.7, "minus": -0.7} if n == 2 else {"zero": 0.0}
    if (ref["N"] != n or ref["detuning_MHz"] != signs or
            ref["x"] != [i / 10 for i in range(131)]):
        raise ValueError("unexpected ED inputs")
    shift = sum(w * eta**2 for w, eta in zip(ref["omega_MHz"], ref["eta"], strict=True))
    if not isclose(ref["bias_MHz"], shift, abs_tol=1e-14, rel_tol=0):
        raise ValueError("inconsistent reorganization energy")
    return ref, pins


def check_row(key, row, n, ref, pins):
    if (row["input_sha256"] != pins or row["id"] != key or row["n"] != n
            or row["plan_revision"] != "5a9f6bdc8c2f" or row["frame"] != "mapped"):
        raise ValueError(f"wrong provenance for {key}")
    if not (0 <= row["norm2_drift"] <= 1e-7 and 0 <= row["max_isometry_error"] <= 2e-10
            and 0 <= row["operator_test_max"] < 1e-12):
        raise ValueError(f"norm, isometry or operator error for {key}")
    for field in ("x", "mode_MHz", "nbar", "eta", "drive_MHz", "bias_MHz"):
        target = "omega_MHz" if field == "mode_MHz" else field
        if row[field] != ref[target]:
            raise ValueError(f"wrong {field} for {key}")
    if (len(row["z"]) != 131 or any(not isfinite(z) or abs(z) > 1+1e-7 for z in row["z"])
            or abs(row["z"][0]-1) > 1e-12):
        raise ValueError(f"invalid spin trace for {key}")
    sign = key.split("_")[1]
    if sign not in ref["detuning_MHz"] or row["detuning_MHz"] != ref["detuning_MHz"][sign]:
        raise ValueError(f"wrong sign for {key}")
    cap, cuts = row["cap"], tuple(row["cutoffs"])
    step, shape = row["step_periods"], row["shape"]
    if cap not in CAPS or step not in STEPS or len(cuts) != n:
        raise ValueError(f"unplanned numerical parameter for {key}")
    changes = {a-b for a,b in zip(cuts, BASE[n], strict=True)}
    if len(changes) != 1 or not changes <= {-2,0,2,4}:
        raise ValueError(f"wrong component-wise cutoffs for {key}")
    if shape not in (("primary",) if n==2 else ("primary","frequency")):
        raise ValueError(f"unexpected tree shape for {key}")
    divisions = round(0.1/step)
    target_id = f"n{n}_{sign}_{shape}_{cap}_{'-'.join(map(str,cuts))}_{divisions}"
    if key != target_id or row["steps"] != 130*divisions:
        raise ValueError(f"parameter or step count mismatch for {key}")
    order = list(range(1, n+1))
    if n==3 and shape=="primary":
        strengths = [abs(w*e) for w,e in zip(ref["omega_MHz"],ref["eta"],strict=True)]
        first = 1 + strengths.index(max(strengths))
        order = [first] + [m for m in order if m != first]
    if row["mode_order"] != order:
        raise ValueError(f"wrong mode grouping for {key}")
    dims = [cuts[m-1]+1 for m in order]
    bonds = [[1,cap,cap,2]] + [[cap,d,d] for d in dims] + [[d,d] for d in dims]
    if n == 3:
        bonds.insert(2, [cap,cap,cap,1])
    if row["bonds"] != bonds:
        raise ValueError(f"unexpected tensor dimensions for {key}")
    missing = 1 - prod(1-(b/(1+b))**(c+1) for b,c in zip(ref["nbar"],cuts,strict=True))
    if not isclose(row["initial_omitted_mass"], missing, rel_tol=0, abs_tol=1e-14):
        raise ValueError(f"thermal support mismatch for {key}")
    return sign,shape,cap,cuts,step


def verify(n, rows=None):
    ref, pins = check_inputs(n)
    if rows is None:
        rows = load_rows(n)
    if not rows:
        raise ValueError(f"No {n}-ion results found")
    index = {}
    diagnostics = {}
    for key, row in sorted(rows.items()):
        param = check_row(key, row, n, ref, pins)
        if param in index:
            raise ValueError(f"duplicate configuration for {key}")
        index[param] = row
        diagnostics[key] = errors(row["z"], ref[param[0]], ref["x"])
    report = dict(N=n, rows=len(rows), diagnostics=diagnostics, settings={},
                  topology=("chain with central spin" if n==2 else "degree-three junction"),
                  peak_MiB=max(row["peak_process_MiB"] for row in rows.values()),
                  max_norm2_drift=max(row["norm2_drift"] for row in rows.values()),
                  max_isometry_error=max(row["max_isometry_error"] for row in rows.values()))
    trace = {}
    for sign in ref["detuning_MHz"]:
        candidates = [p for p in index if p[:2] == (sign, "primary")]
        if not candidates:
            report["settings"][sign] = {"status": "incomplete"}
            continue
        key = max(candidates, key=lambda p: (-p[4], p[3], p[2]))
        _, _, cap, cuts, step = key
        row = index[key]
        targets = {}
        if CAPS.index(cap) > 0:
            targets["cap"] = (sign, "primary", CAPS[CAPS.index(cap)-1], cuts, step)
        targets["cutoff"] = (sign, "primary", cap, tuple(c-2 for c in cuts), step)
        targets["step"] = (sign, "primary", cap, cuts, step*2)
        if n == 3:
            targets["shape"] = (sign, "frequency", cap, cuts, step)
        initial = sorted(p[2] for p in candidates if p[3:] == (BASE[n],0.05))
        last = max(CAPS.index(initial[-1]) if initial else 0, 2)
        missing = [c for c in CAPS[:last+1] if c not in initial]
        result = dict(id=row["id"], vs_ed=diagnostics[row["id"]], comparisons={},
                      initial_caps=initial, missing_initial_caps=missing)
        for label, param in targets.items():
            previous = index.get(param)
            if previous is not None:
                result["comparisons"][label] = dict(id=previous["id"], **errors(row["z"], previous["z"], ref["x"]))
        if n == 3:
            alt = index.get(targets["shape"])
            result["alternate_topology"] = (dict(status="missing") if alt is None else
                dict(status="diagnostic", primary_order=row["mode_order"], alternate_order=alt["mode_order"],
                     vs_ed=diagnostics[alt["id"]], vs_primary=result["comparisons"]["shape"]))
        complete = (not missing and cap >= 24 and step <= 0.05
                    and all(c >= b for c,b in zip(cuts,BASE[n],strict=True))
                    and len(result["comparisons"]) == len(targets))
        converged = complete and all(result["comparisons"][name]["max_abs"] <= 0.001
                                     for name in ("cap", "cutoff", "step"))
        result["status"] = ("incomplete" if not complete else "unresolved" if not converged
                            else "pass" if result["vs_ed"]["max_abs"] <= 0.003 else "fail")
        report["settings"][sign] = result
        if complete:
            trace[sign] = row["z"]
    report["passed"] = all(v["status"] == "pass" for v in report["settings"].values())
    return report, trace


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=[2, 3])
    p.add_argument("--save", action="store_true")
    args = p.parse_args()
    summary, z = verify(args.n)
    if args.save:
        for kind, data in (("report", summary), ("trace", z)):
            if data:
                (HERE / f"{kind}{args.n}.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=1, allow_nan=False))
