# SPDX-License-Identifier: MIT
"""Cap-96 check of the purified thermal MPS against the cap-64 runs.

python -I bench/methods/mps_cap96.py OUT.json [OUT.png]

Reads the phase study’s cap-96 pair from results/mps/phase-audit/, earlier
caps from results/mps/ and the PR #20 references. See CAP96.md. Reports the largest absolute change of
<sigma_z> over the 131 samples, its time, the RMS, and the largest change up to
6.5 periods, for the cap increments 48 -> 64 -> 96 at 0.05 periods per step.
Typicality comparisons give pointwise ratios only (samples are correlated).
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MPS = HERE / "results" / "mps"
PERIODS = np.round(np.linspace(0, 13, 131), 10)


def run(n, cap, sub):
    directory = MPS / "phase-audit" if cap == 96 else MPS
    return json.loads((directory / f"n{n}_{cap}_{sub}.json").read_text())


def compare(a, b):
    d = np.asarray(a) - np.asarray(b)
    i = int(np.argmax(abs(d)))
    return dict(rms=float(np.sqrt(np.mean(d ** 2))), max=float(abs(d[i])), at_periods=float(PERIODS[i]),
                max_to_6p5=float(abs(d[PERIODS <= 6.5]).max()), max_after_9=float(abs(d[PERIODS >= 9]).max()))


def main(out_json, out_png=None):
    out = dict(periods=PERIODS.tolist(), ions={})
    for n in (4, 5):
        r96 = run(n, 96, 2)
        typ = json.loads((HERE / "results" / f"n{n}.json").read_text())["runs"]["typical_converged"]
        se = np.asarray(typ["se"])
        d = np.asarray(r96["sz"]) - np.asarray(typ["sz"])
        out["ions"][str(n)] = dict(
            run=dict(seconds=r96["seconds"], max_norm2_drift=r96["max_norm2_drift"], stats=r96["stats"],
                     source_sha256=r96["source_sha256"], python=r96["python"], numpy=r96["numpy"]),
            increments={"48/2 vs 64/2": compare(run(n, 48, 2)["sz"], run(n, 64, 2)["sz"]),
                        "64/2 vs 96/2": compare(run(n, 64, 2)["sz"], r96["sz"]),
                        "64/1 vs 96/2": compare(run(n, 64, 1)["sz"], r96["sz"])},
            vs_typicality=dict(compare(r96["sz"], typ["sz"]), R=typ["R"],
                               rms_se=float(np.sqrt(np.mean(se ** 2))),
                               mean_sq_ratio_t_gt_0=float(np.mean((d[1:] / se[1:]) ** 2))))
    Path(out_json).write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")
    if out_png:
        figure(out_png)


def figure(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, muted, grid, blue = "#1a1a1a", "#6b6b6b", "#e3e3e3", "#257de0"
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": muted, "xtick.color": muted, "ytick.color": muted})
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
    for ax, n in zip(axes, (4, 5)):
        a = abs(np.asarray(run(n, 48, 2)["sz"]) - np.asarray(run(n, 64, 2)["sz"]))
        b = abs(np.asarray(run(n, 64, 2)["sz"]) - np.asarray(run(n, 96, 2)["sz"]))
        ax.plot(PERIODS, a, color=blue, alpha=0.4, lw=1.6, label="cap 48 → 64")
        ax.plot(PERIODS, b, color=blue, lw=2, label="cap 64 → 96")
        ax.axhline(0.003, color=muted, lw=1, ls="--")
        if n == 4:
            ax.text(0.2, 0.0031, "0.003 target", color=muted, fontsize=8, va="bottom")
        ax.set_xlim(0, 13)
        ax.set_ylim(0, 0.005)
        ax.set_xlabel("Time (bare Rabi periods)")
        ax.grid(True, color=grid, lw=0.6)
        ax.set_title(f"{n} ions, 0.05 periods per step: the 64 → 96 increment\nchanges ⟨σz⟩ by at most {b.max():.4f}",
                     loc="left", fontsize=10, color=ink)
    axes[0].set_ylabel("|Δ⟨σz⟩| between caps")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 1.02))
    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
