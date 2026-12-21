# SPDX-License-Identifier: MIT
"""Fixed five-ion grid. All uncertainty calculations resample entire trajectories."""
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "low_signal")]
from budget import COUNTS, KHZ
from overlap import FIVE, integrals, summarize
from spin import components

STARTS = tuple(range(1, 46, 4))
PRIMARY = ("D21", "D45")
WIDE = "V1_13"


def interval(value, deletes):
    m = len(deletes)
    se = float(np.std(deletes, ddof=1)) * (m-1) / sqrt(m)
    radius = float(t.ppf(.975, m-1)) * se
    v = float(value)
    return dict(estimate=v, se=se, lo=v-radius, hi=v+radius)


def variance(v, deletes, plugin, length, mass):
    out = interval(v, deletes)
    lo, hi = out["lo"], out["hi"]
    if lo > 0:
        sd = dict(status="resolved", estimate=sqrt(v), lo=sqrt(lo), hi=sqrt(hi))
    elif hi >= 0:
        sd = dict(status="upper_only", hi=sqrt(hi))
    else:
        sd = dict(status="empty", hi=None)
    # A separate one-sided bound on the norm of the population mean of
    # centred paths. Project onto its fixed true direction before Hoeffding.
    factor = sqrt(length/(length-1))
    bound = mass * factor
    upper = min(bound, sqrt(plugin) + bound*sqrt(2*log(20)/len(deletes)))
    return dict(**out, plugin=float(plugin), sd=sd, hoeffding_upper=upper,
                support_radius=(1-mass)*factor)


def spin_windows(paths, mass):
    x = np.asarray(paths, dtype=float)
    if x.shape not in ((16, 981), (64, 981)) or not np.isfinite(x).all():
        raise ValueError("Wrong spin grid")
    values, reports = {}, {}

    def add(key, sample):
        v, loo, naive = components(sample[None, :, :])
        values[key] = v[0], loo[0]
        reports[key] = variance(v[0], loo[0], naive[0], sample.shape[1], mass)

    for a in STARTS:
        add(f"V{a}", x[:, 20*a:20*(a+4)+1])
    add(WIDE, x[:, 20:261])
    base, ref = values["V9"]
    for a in STARTS:
        if a <= 9:
            continue
        v, loo = values[f"V{a}"]
        key = f"D{a}"
        values[key] = v-base, loo-ref
        result = interval(*values[key])
        reports[key] = dict(**result, decline=result["hi"] < 0,
                            plugin=reports[f"V{a}"]["plugin"]-reports["V9"]["plugin"])
    return reports, values


def group(draws):
    mass, initial = draws[0]["mass"], draws[0]["initial"]
    spin, raw = spin_windows([x["spin"] for x in draws], mass)
    y = [x["overlap"] for x in draws]
    purity = summarize(y, mass, initial)
    _, q = integrals(y)
    qloo = (q.sum()-q)/(len(q)-1)
    if np.any(qloo <= 0):
        raise ValueError("Nonpositive deleted purity")
    for key, deleted in (("Q", qloo), ("D", 1/qloo), ("G", initial/qloo)):
        raw[key] = purity[key]["estimate"], deleted
    labels = {key: spin[key]["decline"] for key in PRIMARY}
    labels.update({key: spin[key]["sd"]["status"] for key in ("V9","V21","V45",WIDE)})
    labels.update({key: purity[key+"_label"] for key in ("D","G")})
    return dict(spin=spin, purity=purity, both_decline=all(labels[k] for k in PRIMARY)), raw, labels


def paired(left, right):
    """Right minus left, using the same sixteen phase indices, including for inverses."""
    _, a, la = left
    _, b, lb = right
    shifts = {}
    for key in ("V9", "V21", "V45", WIDE, *PRIMARY, "Q", "D", "G"):
        if len(a[key][1]) != 16 or len(b[key][1]) != 16:
            raise ValueError("Use the paired prefix")
        r = interval(b[key][0]-a[key][0], b[key][1]-a[key][1])
        shifts[key] = dict(**r, excludes_zero=r["hi"] < 0 or r["lo"] > 0)
    changed = [key for key in la if la[key] != lb[key]]
    return dict(shifts=shifts, changed=changed,
                flag=bool(changed) or any(row["excludes_zero"] for row in shifts.values()))


def score_grid(data):
    if set(data) != set(KHZ):
        raise ValueError("Require the full detuning grid")
    cells = {}
    for d in KHZ:
        if {k: len(v) for k,v in data[d].items()} != COUNTS:
            raise ValueError("Incomplete boxes or draw counts")
        groups = {k: group(data[d][k]) for k in COUNTS}
        groups["prefix"] = group(data[d]["main"][:16])
        checks = {name: paired(groups[a], groups[b]) for name,a,b in (
            ("dynamics", "low", "bridge"), ("support", "bridge", "prefix"),
            ("total", "low", "prefix"))}
        cells[str(d)] = dict(**{k: g[0] for k,g in groups.items()}, paired=checks)
    primary = [c["main"] for c in cells.values()]
    counts = {k: sum(c["spin"][k]["decline"] for c in primary) for k in PRIMARY}
    counts["both"] = sum(c["both_decline"] for c in primary)
    envelopes = {}
    for key in ("D","G"):
        labels = [c["purity"][key+"_label"] for c in primary]
        status = "miss" if "outside" in labels else "unresolved" if "unresolved" in labels else "inside"
        envelopes[key] = dict(status=status, **{k: labels.count(k) for k in ("inside","outside","unresolved")})
    return dict(decline_counts=counts, all_both=counts["both"] == len(KHZ),
                envelopes=envelopes, original_forecasts=FIVE, cells=cells)
