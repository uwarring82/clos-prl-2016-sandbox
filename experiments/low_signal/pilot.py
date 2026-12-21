# SPDX-License-Identifier: MIT
"""Replay previously inspected five-ion windows from archived columns only.

python -I experiments/low_signal/pilot.py
The two cap-96 MPS traces are comparators, not exact references. No new draws.
"""
import json
from math import ceil, fsum, isclose, pi, prod, sqrt
from pathlib import Path
from statistics import fmean, variance
import sys

from scipy.special import jv

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "bench/methods"))
from cap96_records import MPS, RESULTS, read


def phase_stats(rows):
    """Time rows by draw. Delete one entire trajectory for each jackknife replicate."""
    n = len(rows[0])
    plug = variance(fmean(row) for row in rows)
    # Plug-in minus the empirical temporal noise variance of the mean.
    def cross(data):
        per_draw = fmean(variance(column) for column in zip(*data, strict=True))
        return (len(data[0]) * variance(fmean(row) for row in data) - per_draw) / (len(data[0]) - 1)

    v = cross(rows)
    loo = [cross([r[:i] + r[i+1:] for r in rows]) for i in range(n)]
    se = sqrt(variance(loo) / n) * (n - 1)
    # Independent ordered-pair identity with local means removed per draw.
    means = [fmean(c) for c in zip(*rows, strict=True)]
    centered = [[a-b for a, b in zip(row, means, strict=True)] for row in rows]
    pairs = fsum(fsum(r)**2 - fsum(a*a for a in r) for r in centered)
    if not isclose(v, pairs / (n * (n - 1) * (len(rows) - 1)), abs_tol=1e-14):
        raise ArithmeticError("Cross-draw variance mismatch")
    return dict(cross_variance=v, jackknife_se=se, plugin_variance=plug,
                plugin_excess_fraction=(plug - v) / v,
                draw_sd_rms=sqrt(fmean(variance(r) for r in rows)))


def matvec_budget(parameters, cuts, rate):
    """Count Chebyshev terms as in SpinModes.step at resonance, without propagation."""
    drive = parameters["Om"]
    half = (sum(w*c for w, c in zip(parameters["omega"], cuts, strict=True)) + drive)/2 + 1e-9
    x = 2*pi*half/(rate*drive)
    k = ceil(x + 10*x**(1/3) + 20)
    while k > 1 and max(abs(jv(k, x)), abs(jv(k-1, x))) < 1e-12:
        k -= 1
    return k * rate


def replay():
    hashes = {}

    def load(path, notes, original=None):
        data, digest = read(ROOT, path, original or path, notes)
        hashes[path.as_posix()] = digest
        return data

    source = RESULTS / "n5.json"
    rec = load(source, ("mps-96", "phases"))
    grid = rec["periods"]
    ref = rec["runs"]["typical_converged"]
    cuts = ref["cutoffs"]
    mass = prod(1 - (m/(1+m))**(c+1) for m, c in zip(rec["parameters"]["nbar"], cuts, strict=True))
    if (len(grid) != 131 or any(abs(t-i/10) > 1e-13 for i, t in enumerate(grid))
            or cuts != [5, 11, 12, 9, 21] or not isclose(mass, ref["retained"], rel_tol=1e-12)):
        raise ValueError("Check archived box or time grid")

    path = MPS / "n5_96_2.json"
    mps = {"spin96": load(path, ("mps-96",)),
           "phase96": load(MPS / "phase-audit" / path.name, ("phases",), path)}
    ensembles = {seed: load(RESULTS / f"phases/n5_s{seed}.json", ("phases",)) for seed in (7, 8)}
    for run in [*mps.values(), *ensembles.values()]:
        if run["source_sha256"] != hashes[source.as_posix()] or run["cutoffs"] != cuts:
            raise ValueError("Source mismatch")
    for seed, run in ensembles.items():
        rows = run["sz_time_by_column"]
        if (run["seed"] != seed or run["R"] != 16 or run["workers"] != 8 or run["periods"] != grid
                or len(rows) != len(grid) or any(len(r) != 16 for r in rows)):
            raise ValueError("Unexpected phase record")

    rates = {str(r): matvec_budget(rec["parameters"], cuts, r) for r in (10, 20)}
    if rates["10"] * 13 != ref["matvecs"]:
        raise ValueError("Archived recurrence cost differs")
    seconds = fmean(r["seconds"] for r in ensembles.values())

    def windows(scale):
        out = {}
        for start in [1, 5, 9]:
            sl = slice(10*start, 10*(start+4)+1)
            out[str(start)] = dict(
                mps_variance={key: variance(scale*z for z in run["sz"][sl]) for key, run in mps.items()},
                **{f"seed_{seed}": phase_stats([[scale*z for z in row] for row in run["sz_time_by_column"][sl]])
                   for seed, run in ensembles.items()})
        return out

    return dict(ions=5, kHz=0, prior_only=True, cutoffs=cuts, retained_mass=mass,
                draws_per_seed=16, inclusive_width_periods=4, intervals_per_period=10, ddof=1,
                draw_sd_rms="RMS over time of sample SD across draws",
                matvecs_per_period_by_rate=rates,
                projected_minutes_to_49={
                    rate: seconds*49*cost/ref["matvecs"]/60 for rate, cost in rates.items()},
                archived_replay_0_to_13={str(seed): dict(workers=r["workers"], seconds=r["seconds"],
                    box_draw_sd_rms_1_to_13=sqrt(fmean(variance(row) for row in r["sz_time_by_column"][10:])))
                    for seed, r in ensembles.items()},
                box_by_start=windows(1.0), raw_by_start=windows(mass), input_sha256=hashes)


def display(x):
    """Round floating summaries for stable comparisons across Python versions."""
    if isinstance(x, dict):
        return {k: display(v) for k, v in x.items()}
    return float(f"{x:.11g}") if isinstance(x, float) else x


if __name__ == "__main__":
    print(json.dumps(display(replay()), indent=1, allow_nan=False))
