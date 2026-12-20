# SPDX-License-Identifier: MIT
"""Check all archived one-ion Julia settings without re-evaluating the solver."""
import hashlib
import json
from math import sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def read(path):
    return json.loads(path.read_text())


def errors(z, ref, x):
    if len(z) != len(ref) or len(z) != len(x):
        raise ValueError("unmatched trace lengths")
    delta = [abs(a - b) for a, b in zip(z, ref)]
    peak = max(delta)
    return dict(max_abs=peak, rms=sqrt(sum(v * v for v in delta) / len(delta)),
                peak_x=x[delta.index(peak)])


def main():
    ref = read(HERE.parent / "reference" / "stage0.json")
    trace = read(HERE / "trace.json")
    rows = {p.stem: read(p) for p in (HERE / "runs").glob("*.json")}
    if len(rows) != 19:
        raise ValueError("expected 18 primary runs and one native-time trajectory")
    pins = rows["mapped_8_22_2_zero"]["input_sha256"]
    for name, digest in pins.items():
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"source mismatch for {name}")
    for key, row in rows.items():
        if row["input_sha256"] != pins or row["id"] != key:
            raise ValueError(f"wrong provenance for {key}")
        if row["norm2_drift"] > 1e-7:
            raise ValueError(f"norm drift for {key}")
    stats = {}
    gates = []
    cases = {"cap_8": "mapped_8_22_2", "cap_16": "mapped_16_22_2",
             "cutoff_18": "mapped_32_18_2", "step_0.10": "mapped_32_22_1",
             "lab": "lab_32_22_2"}
    for sign, delta in ref["detuning_MHz"].items():
        z = trace[sign]
        if rows[f"mapped_32_22_2_{sign}"]["z"] != z:
            raise ValueError(f"fine trace mismatch for {sign}")
        result = {"dense": errors(z, ref[sign], ref["x"])}
        for name, setting in cases.items():
            row = rows[setting + "_" + sign]
            if row["x"] != ref["x"] or row["detuning_MHz"] != delta:
                raise ValueError(f"wrong grid or sign for {setting}")
            result[name] = errors(z, row["z"], ref["x"])
        gates.append(result["dense"]["max_abs"] <= 0.003 and
                     all(result[k]["max_abs"] <= 0.001 for k in
                         ("cap_16", "cutoff_18", "step_0.10")))
        stats[sign] = result
    native = rows["mapped_32_22_2_native"]
    lookup = dict(zip(native["x"], native["z"]))
    for label in ("archive", "measured"):
        x = ref[label + "_x"]
        if [lookup[t] for t in x] != trace[label]:
            raise ValueError(f"incorrect native grid for {label}")
        stats[label] = {suffix: errors(trace[label], ref[f"{label}_{suffix}"], x)
                        for suffix in ("ed", "z")}
    report = dict(pass_stage0=all(gates), statistics=stats,
                  max_norm2_drift=max(r["norm2_drift"] for r in rows.values()),
                  peak_MiB=max(r["peak_process_MiB"] for r in rows.values()),
                  process_wall_s=native["process_elapsed_s"],
                  compilation_s=native["process_compile_s"])
    print(json.dumps(report, indent=1, allow_nan=False))
    return report


if __name__ == "__main__":
    main()
