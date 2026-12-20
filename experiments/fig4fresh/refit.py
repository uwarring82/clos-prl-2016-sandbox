# SPDX-License-Identifier: MIT
"""Post-hoc scaling audit of the archived Fig. 4 grids. No new dynamics.

The naive SE assumes independent homoskedastic log residuals. The grid is
deterministic and selected. Use the SE as a descriptive scale only.
"""
from hashlib import sha256
import json
from math import comb, exp, fsum, log, prod, sqrt
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[2]
SCORES = {
    "results/fig4time/score.json": "51fc5e007fc46cf9b174135d17043cabd8820844571840f612e8621ade3cddd8",
    "results/fig4return/score.json": "e6162713bb18f3eb88c0d99e8683011115033441ea369d796ee8b0ce9f4abce5",
}
HIGH = {1: 30, 2: 22, 3: 12, 4: 6}
KINDS = ("component", "mixed")


def read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"{path.name} changed")
    return json.loads(data)


def centre(values, groups):
    means = {k: fmean(v for v, g in zip(values, groups, strict=True) if g == k)
             for k in set(groups)}
    return [v - means[g] for v, g in zip(values, groups, strict=True)]


def fit(rows, kind, sd_time, d_time, within):
    """OLS log SD = intercept - p log D by centring both axes."""
    groups = [r["n"] if within else 0 for r in rows]
    x = centre([log(r[kind][d_time]) for r in rows], groups)
    y = centre([log(r["sd"][sd_time]) for r in rows], groups)
    xx = fsum(v*v for v in x)
    p = -fsum(a*b for a, b in zip(x, y))/xx
    dof = len(x) - len(set(groups)) - 1
    rss = fsum((b + p*a)**2 for a, b in zip(x, y))
    return dict(p=p, naive_se=sqrt(rss/(dof*xx)), dof=dof, log_d_ss=xx)


def refit(rows, kind):
    d = [r[kind]["inf"] for r in rows]
    scaled = [r["sd"]["inf"] * sqrt(v) for r, v in zip(rows, d)]
    out = dict(settings=len(rows), dimension_ratio=max(d)/min(d),
               sd_sqrt_d_range=[min(scaled), max(scaled)],
               sd_sqrt_d_geomean=exp(fmean(map(log, scaled))))
    for s, t in (("inf", "inf"), ("12", "inf"), ("12", "12")):
        out[f"sd{s}_d{t}"] = {"within": fit(rows, kind, s, t, True),
                              "pooled": fit(rows, kind, s, t, False)}
    return out


def changes(cells, start):
    """Effect of a cutoff change on *coordinates only* within N = 4.

    For fixed y and centred x = log D, the through-centroid exponent is
    p = -x.y / (x.x). A constant offset in log D cancels. The norm of
    the change in -x/(x.x) bounds |delta p| per unit norm of centred y.
    This requires no SD at cutoffs 7 and 8.
    """
    series = {}
    for nc in (start, start+1):
        series[nc] = {r["detuning_MHz"]: log(r["high"] if nc == start+1 else r["low"])
                      for r in cells if r["nc"] == start+1}
    if len(series[start]) != 9 or series[start].keys() != series[start+1].keys():
        raise ValueError("Incomplete cutoff comparison")
    lo, hi = [[values[d] for d in sorted(values)] for values in series.values()]
    delta = [b-a for a, b in zip(lo, hi)]
    u, v = [centre(z, [4]*9) for z in (lo, hi)]
    uu, vv = [fsum(a*a for a in z) for z in (u, v)]
    return dict(mean_log_shift=fmean(delta),
                max_abs_centred_log_shift=max(abs(a-b) for a, b in zip(u, v)),
                slope_bound_per_unit_centred_log_sd_norm=sqrt(
                    fsum((a/uu - b/vv)**2 for a, b in zip(u, v))))


def thermal_support():
    """Four independent geometric modes, first ratio 7/17, others 1/2."""
    q = 7/17
    # The three equal modes total j excitations in (j+2 choose 2) ways.
    cap = 16
    mass = fsum((1-q)*q**i * comb(j+2, 2)*.5**(j+3)
                for i in range(cap+1) for j in range(cap+1-i))
    return dict(total_16=dict(size=2*comb(cap+4, 4), retained=mass),
                box_8=dict(size=2*9**4, retained=prod(1-t**9 for t in (q, .5, .5, .5))))


def analyze(root):
    old, cutoff = [read(root / name, digest) for name, digest in SCORES.items()]
    rows = []
    for name, digest in sorted(old["records"].items()):
        r = read(root / "results/fig4time/runs" / name, digest)["result"]
        if r["nc"] != HIGH[r["n"]]:
            continue
        w, = [w for w in r["windows"] if w["length"] == 12]
        row = {"n": r["n"], "sd": {"inf": r["sd_inf"], "12": w["sd"]["20"]}}
        for k in KINDS:
            row[k] = {"inf": r[f"d_{k}_inf"], "12": w[f"d_{k}"]}
        rows.append(row)
    if [sum(r["n"] == n for r in rows) for n in HIGH] != [11, 12, 4, 9]:
        raise ValueError("Unexpected archived settings")
    fits = {}
    for group in ("1", "2", "3", "4", "23", "123", "1234"):
        selected = [r for r in rows if str(r["n"]) in group]
        fits[group] = {kind: refit(selected, kind) for kind in KINDS}
    shifts = {}
    for k in KINDS:
        for t in ("12", "inf"):
            points = [r for r in cutoff["rows"] if r["kind"] == k and r["duration"] == t]
            shifts[f"{k}_{t}"] = {f"{a}_{a+1}": changes(points, a) for a in (5, 6, 7)}
    return dict(input_sha256=SCORES, high_cutoffs=HIGH, fits=fits,
                four_ion_coordinate_changes=shifts, four_ion_thermal_support=thermal_support())


if __name__ == "__main__":
    print(json.dumps(analyze(ROOT), allow_nan=False, indent=1))
