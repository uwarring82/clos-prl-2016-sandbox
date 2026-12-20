# SPDX-License-Identifier: MIT
"""Replay the comparison of the two independently archived cap-96 runs."""
from hashlib import sha256
import json
from math import fsum, sqrt
from pathlib import Path
from statistics import stdev

ROOT = Path(__file__).resolve().parents[2]
RESULTS = Path("bench/methods/results")
MPS = RESULTS / "mps"


def read(root, path, original, notes):
    """Match the current bytes to the original path in each specified DFN manifest."""
    data = (root / path).read_bytes()
    digest = sha256(data).hexdigest()
    for note in notes:
        source = (root / "notes" / f"2026-12-19-{note}.md").read_text(encoding="utf-8")
        manifest = source.split("```sha256\n", 1)[1].split("\n```", 1)[0].splitlines()
        if f"{digest}  {original.as_posix()}" not in manifest:
            raise ValueError(f"{path} differs from {note} manifest")
    return json.loads(data), digest


def compare(n, root=ROOT):
    spin = ("mps-96",)
    phase = ("mps-cap96", "phases")
    source = RESULTS / f"n{n}.json"
    record, source_hash = read(root, source, source, spin + phase)
    times = record["periods"]
    if len(times) != 131 or any(abs(t - i/10) > 1e-13 for i, t in enumerate(times)):
        raise ValueError("Unexpected time grid")
    hashes, traces = {}, {}
    for key, cap, folder, notes in [
        ("baseline64", 64, MPS, spin + phase),
        ("spin96", 96, MPS, spin),
        ("phase96", 96, MPS / "phase-audit", phase),
    ]:
        name = f"n{n}_{cap}_2.json"
        row, digest = read(root, folder / name, MPS / name, notes)
        if (row["source_sha256"] != source_hash or row["N"] != n or row["substeps"] != 2
                or row["cap_per_spin"] != cap or len(row["sz"]) != len(times)
                or row["cutoffs"] != record["runs"]["typical_converged"]["cutoffs"]):
            raise ValueError(f"Inconsistent input for {key}")
        hashes[(folder / name).as_posix()] = digest
        traces[key] = row["sz"]
    diff = [abs(a-b) for a, b in zip(traces["spin96"], traces["phase96"], strict=True)]
    peak = max(diff)
    sd = {k: stdev(z[10:]) for k, z in traces.items()}
    changes = {k: (sd[k]-sd["baseline64"]) / sd["baseline64"] for k in ("spin96", "phase96")}
    return dict(ions=n, input_sha256=hashes, max_abs=peak, peak_period=diff.index(peak)/10,
                rms=sqrt(fsum(d*d for d in diff)/len(diff)), sample_sd=sd,
                relative_sd_change=changes)


def report():
    return dict(observable="spin z expectation at zero detuning", step_periods=0.05,
                sampling_periods=0.1, comparison_inclusive=[0, 13], comparison_samples=131,
                sd_inclusive=[1, 13], sd_samples=121, sd_ddof=1,
                records=[compare(n) for n in (4, 5)])


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
