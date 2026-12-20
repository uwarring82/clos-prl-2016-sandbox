# SPDX-License-Identifier: MIT
"""Recheck the readout, separate dynamics from support and replay the scores.

Reads stored records only. Descriptive refits are labelled and never enter
the frozen decision.
"""
import json
from math import fsum, isclose, log, sqrt
from pathlib import Path
from statistics import fmean, stdev
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "fig4fresh"), str(HERE)]
from audit import bracket, support
from forecast import ARMS, OUT, PRIMARY, TIMES

ROOT = HERE.parents[1]
NOMINAL = ROOT / "results/fig4fresh/runs"
LIMIT = {"mixed": 0.005, "sd": 0.01}


def load(stage, n, j):
    return json.loads((OUT / "runs" / f"{stage}{n}_{j}.json").read_bytes())


def check_box(b, trace=None):
    mass, purity, _ = support(b["nbar"], b["support"])
    if not (isclose(mass, b["mass"], rel_tol=1e-12) and isclose(purity, b["initial_purity"], rel_tol=1e-12)):
        raise ValueError("Thermal support mismatch")
    if trace is not None:
        if len(trace) != 481 or max(map(abs, trace)) > mass + 1e-10:
            raise ValueError("Trace length or range")
        for step, field in ((2, "sd"), (1, "sd40")):
            if not isclose(stdev(trace[::step]), b["12"][field], rel_tol=1e-12):
                raise ValueError("Trace SD mismatch")


def rows():
    out = []
    for arm, (n, means) in ARMS.items():
        for j in range(10):
            f, t = load("f", n, j), load("t", n, j)
            ref = json.loads((NOMINAL / f"t{n}_{j}.json").read_bytes())
            if not (f["kHz"] == t["kHz"] == round(1000*ref["detuning_MHz"])):
                raise ValueError("Grid mismatch")
            boxes = t["arms"][arm]
            lo, mid, hi = (boxes[k] for k in ("low", "bridge", "high"))
            if hi["nbar"] != means or mid["support"] != lo["support"] or mid["nc"] != hi["nc"]:
                raise ValueError("Box mismatch")
            check_box(lo), check_box(mid), check_box(hi, hi["trace"])
            hi = dict(hi, dimension=2 * (hi["nc"] + 1)**n)
            rec = dict(arm=arm, n=n, kHz=t["kHz"])
            # Purities from the readout pass against the locked feature pass.
            rec["purity_recheck"] = max(abs(1 / (hi[x]["mixed"] * f["arms"][arm][x]) - 1) for x in TIMES)
            rec["cadence"] = hi["12"]["sd40"] / hi["12"]["sd"] - 1
            rec["tolerance"] = max(abs(b["inf"][k + s] / b["inf"][k] - 1) for b in (lo, mid, hi)
                                   for s in ("_fine", "_coarse") for k in ("mixed", "sd"))
            for x in TIMES:
                shell = bracket(mid, x, hi)
                for k in ("mixed", "sd"):
                    if not shell[k][0] - 1e-10 <= hi[x][k] <= shell[k][1] + 1e-10:
                        raise ValueError(f"{arm} {t['kHz']} {x} {k} outside its support bracket")
                full = bracket(hi, x)
                change = {b: log(boxes[b][x]["sd"] / ref["boxes"][b][x]["sd"]) for b in ("low", "bridge", "high")}
                rec[x] = dict(
                    dynamics={k: mid[x][k] / lo[x][k] - 1 for k in ("mixed", "sd")},
                    support={k: hi[x][k] / mid[x][k] - 1 for k in ("mixed", "sd")},
                    tail_width={k: full[k][1] / full[k][0] - 1 for k in ("mixed", "sd")},
                    log_change=change,
                    G=hi["initial_purity"] * hi[x]["mixed"],
                    G0=ref["boxes"]["high"]["initial_purity"] * ref["boxes"]["high"][x]["mixed"],
                    B_ratio=ref["boxes"]["high"]["initial_purity"] / hi["initial_purity"])
                rec[x]["flags"] = sorted(k for k in LIMIT if abs(hi[x][k] / lo[x][k] - 1) > LIMIT[k])
            out.append(rec)
    return out


def rescore():
    """Recompute every error from the three tables without score.py."""
    frozen = json.loads((OUT / "frozen.json").read_bytes())
    q = {(r["arm"], r["kHz"]): r for r in json.loads((OUT / "Q.json").read_bytes())}
    s = {(r["arm"], r["kHz"]): r for r in json.loads((OUT / "SD.json").read_bytes())}
    saved = json.loads((OUT / "score.json").read_bytes())
    worst = 0.
    for t in TIMES:
        m = frozen["models"][t]
        err = {}
        for f in frozen["forecasts"]:
            k = f["arm"], f["kHz"]
            x = log(f["B_ratio"])
            z = log(frozen["arms"][f["arm"]]["purity"] / q[k][t] / f[t]["G0"])
            obs = log(s[k][t] / f[t]["s0"])
            pred = dict(unchanged=0., fixed_gain=-m["both"]["b"]*x, fixed_baseline=-m["both"]["g"]*z,
                        **{name: -m[name]["b"]*x - m[name]["g"]*z
                           for name in ("both", "B_only", "G_only", "tied", "without_four")})
            for group in (f["arm"],) + (("primary",) if f["arm"] in PRIMARY else ()):
                for name, value in pred.items():
                    err.setdefault(group, {}).setdefault(name, []).append(value - obs)
        for group, models in err.items():
            for name, e in models.items():
                mine = dict(rmse=sqrt(fmean(v*v for v in e)), bias=fmean(e))
                theirs = saved[t]["errors"][group][name]
                worst = max(worst, *(abs(mine[k] - theirs[k]) for k in mine))
        rivals = min(sqrt(fmean(v*v for v in err["primary"][k])) for k in ("unchanged", "B_only", "G_only", "tied"))
        both = sqrt(fmean(v*v for v in err["primary"]["both"]))
        met = both <= 0.95*rivals and all(
            sqrt(fmean(v*v for v in err[a]["both"])) < sqrt(fmean(v*v for v in err[a]["unchanged"])) for a in PRIMARY)
        if met != saved[t]["criterion_met"]:
            raise ValueError("Decision mismatch")
    if worst > 1e-12:
        raise ValueError("Score mismatch")
    return worst


def ols(x, z, y):
    """Two regressors through the origin, by the normal equations."""
    a, b, c = fsum(v*v for v in x), fsum(u*v for u, v in zip(x, z)), fsum(v*v for v in z)
    p, r = fsum(u*v for u, v in zip(x, y)), fsum(u*v for u, v in zip(z, y))
    det = a*c - b*b
    return (p*c - b*r) / det, (a*r - b*p) / det


def describe(records):
    """Post-scoring summaries. Exponents are minus the slope in log SD."""
    out = {}
    for t in TIMES:
        arms = {}
        for arm in ARMS:
            group = [r for r in records if r["arm"] == arm]
            change = [r[t]["log_change"]["high"] for r in group]
            entry = dict(log_change=[min(change), max(change)],
                         gain_ratio=[min(r[t]["G"] / r[t]["G0"] for r in group),
                                     max(r[t]["G"] / r[t]["G0"] for r in group)])
            if arm in PRIMARY:
                b = [-c / log(r[t]["B_ratio"]) for c, r in zip(change, group)]
                entry["preparation_exponent"] = dict(mean=fmean(b), min=min(b), max=max(b))
            arms[arm] = entry
        main = [r for r in records if r["arm"] in PRIMARY]
        b, g = ols([-log(r[t]["B_ratio"]) for r in main], [-log(r[t]["G"] / r[t]["G0"]) for r in main],
                   [r[t]["log_change"]["high"] for r in main])
        out[t] = dict(arms=arms, refit_30_pairs=dict(b=b, g=g))
    return out


def summary(records):
    def worst(f, group):
        return max((abs(f(r)) for r in group), default=0.)
    out = dict(rows=len(records), purity_recheck=worst(lambda r: r["purity_recheck"], records),
               tolerance=worst(lambda r: r["tolerance"], records), score_replay=rescore(), by_arm={})
    for arm in ARMS:
        group = [r for r in records if r["arm"] == arm]
        entry = dict(cadence=worst(lambda r: r["cadence"], group))
        for t in TIMES:
            entry[t] = dict(
                dynamics={k: worst(lambda r: r[t]["dynamics"][k], group) for k in LIMIT},
                support={k: worst(lambda r: r[t]["support"][k], group) for k in LIMIT},
                tail_width={k: worst(lambda r: r[t]["tail_width"][k], group) for k in LIMIT},
                contrast_shift=worst(lambda r: max(abs(r[t]["log_change"][b] - r[t]["log_change"]["high"])
                                                   for b in ("low", "bridge")), group),
                flagged={k: sum(k in r[t]["flags"] for r in group) for k in LIMIT})
        out["by_arm"][arm] = entry
    if out["purity_recheck"] > 1e-9:
        raise ValueError("Readout purities differ from the locked features")
    return out


if __name__ == "__main__":
    data = rows()
    print(json.dumps(dict(summary=summary(data), descriptive=describe(data), records=data),
                     indent=1, allow_nan=False))
