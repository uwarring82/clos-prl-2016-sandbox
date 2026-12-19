# SPDX-License-Identifier: MIT
"""Bond-cap and step convergence of the purified thermal MPS (four and five ions).

python -I bench/methods/mps_convergence.py OUT.json [OUT.png]

Reads the saved runs in bench/methods/results/mps/ (n{N}_{cap}_{substeps}.json,
large boxes; *_small.json, small boxes against dense ED) and the PR #20
typicality references, and writes every comparison quoted in
notes/2026-12-19-mps-convergence.md. A difference is the largest absolute
change of <sigma_z> over the 131 samples, with its time, the RMS over all
samples, and the largest change up to 6.5 periods. Typicality comparisons
report pointwise ratios only; neighbouring samples are correlated, so they are
not a goodness-of-fit test.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MPS = HERE / "results" / "mps"
PERIODS = np.round(np.linspace(0, 13, 131), 10)
LARGE = [(16, 1), (24, 1), (32, 1), (40, 1), (48, 1), (64, 1), (24, 2), (40, 2), (48, 2), (64, 2)]
SMALL = [(32, 1), (48, 1), (48, 2), (64, 1)]
PAIRS = [((40, 1), (48, 1)), ((48, 1), (64, 1)), ((40, 2), (48, 2)), ((48, 2), (64, 2)),
         ((40, 1), (40, 2)), ((48, 1), (48, 2)), ((64, 1), (64, 2))]


def run(n, cap, sub, small=False):
    return json.loads((MPS / f"n{n}_{cap}_{sub}{'_small' if small else ''}.json").read_text())


def compare(a, b):
    d = np.asarray(a) - np.asarray(b)
    i = int(np.argmax(abs(d)))
    return dict(rms=float(np.sqrt(np.mean(d ** 2))), max=float(abs(d[i])), at_periods=float(PERIODS[i]),
                max_to_6p5=float(abs(d[PERIODS <= 6.5]).max()))


def main(out_json, out_png=None):
    out = dict(periods=PERIODS.tolist(), ions={})
    for n in (4, 5):
        rows = dict(runs={}, pairs={}, small_vs_dense={}, vs_typicality={})
        for cap, sub in LARGE:
            r = run(n, cap, sub)
            rows["runs"][f"{cap}/{sub}"] = dict(seconds=r["seconds"], max_norm2_drift=r["max_norm2_drift"],
                                                 cap_hits=r["stats"]["cap_hits"], worst_tail=r["stats"]["worst_tail"],
                                                 source_sha256=r["source_sha256"])
        for p, q in PAIRS:
            rows["pairs"][f"{p[0]}/{p[1]} vs {q[0]}/{q[1]}"] = compare(run(n, *p)["sz"], run(n, *q)["sz"])
        for cap, sub in SMALL:
            r = run(n, cap, sub, True)
            rows["small_vs_dense"][f"{cap}/{sub}"] = dict(rms=r["rms_gap"], max=r["max_gap"],
                                                          at_periods=r["peak_period"], max_norm2_drift=r["max_norm2_drift"])
        typ = json.loads((HERE / "results" / f"n{n}.json").read_text())["runs"]["typical_converged"]
        se = np.asarray(typ["se"])
        for cap, sub in ((64, 1), (64, 2)):
            z = np.asarray(run(n, cap, sub)["sz"])
            c = compare(z, typ["sz"])
            c.update(R=typ["R"], rms_se=float(np.sqrt(np.mean(se ** 2))),
                     mean_sq_ratio_t_gt_0=float(np.mean(((z - typ["sz"])[1:] / se[1:]) ** 2)))
            rows["vs_typicality"][f"{cap}/{sub}"] = c
        out["ions"][str(n)] = rows
    Path(out_json).write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    if out_png:
        figure(out_png)


def figure(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, muted, grid = "#1a1a1a", "#6b6b6b", "#e3e3e3"
    blue = "#257de0"
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": muted, "xtick.color": muted, "ytick.color": muted})
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
    for ax, n in zip(axes, (4, 5)):
        lines = [((48, 1), (64, 1), "cap 48 → 64, step 0.1", 0.45, "-"),
                 ((48, 2), (64, 2), "cap 48 → 64, step 0.05", 1.0, "-"),
                 ((64, 1), (64, 2), "step 0.1 → 0.05, cap 64", 1.0, ":")]
        for p, q, label, alpha, ls in lines:
            d = abs(np.asarray(run(n, *p)["sz"]) - np.asarray(run(n, *q)["sz"]))
            ax.plot(PERIODS, d, color=blue if ls == "-" else ink, alpha=alpha, lw=1.6, ls=ls, label=label)
        ax.axhline(0.003, color=muted, lw=1, ls="--")
        if n == 4:
            ax.text(0.2, 0.0031, "0.003 target", color=muted, fontsize=8, va="bottom")
        ax.set_xlim(0, 13)
        ax.set_ylim(0, 0.0050)
        ax.set_xlabel("Time (bare Rabi periods)")
        ax.grid(True, color=grid, lw=0.6)
        early = max(abs(np.asarray(run(n, *p)["sz"]) - np.asarray(run(n, *q)["sz"]))[PERIODS <= 6.5].max()
                    for p, q, *_ in lines)
        late = max(abs(np.asarray(run(n, *p)["sz"]) - np.asarray(run(n, *q)["sz"])).max() for p, q, *_ in lines)
        ax.set_title(f"{n} ions: changes stay below {early * 1e4:.1f}×10⁻⁴ to 6.5 periods,\n"
                     f"then reach {late * 1e3:.1f}×10⁻³ after 9 periods", loc="left", fontsize=10, color=ink)
    axes[0].set_ylabel("|Δ⟨σz⟩| between runs")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 1.02))
    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
