# SPDX-License-Identifier: MIT
"""Plot per-pair exponents from the archived preparation audit. No simulation."""
import json
from math import isclose, log
from pathlib import Path
from statistics import fmean
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
HORIZONS = (("inf", "Infinite time"), ("12", "12 periods"))
ARMS = (("half2", "2 ions, halved", "#00776d", "o"),
        ("double2", "2 ions, doubled", "#bf511a", "^"),
        ("half3", "3 ions, halved", "#6352a5", "s"))


def series(audit, arm, time):
    rows = sorted((r for r in audit["records"] if r["arm"] == arm), key=lambda r: r["kHz"])
    x = [r["kHz"]/1000 for r in rows]
    b = [-r[time]["log_change"]["high"]/log(r[time]["B_ratio"]) for r in rows]
    ref = audit["descriptive"][time]["arms"][arm]["preparation_exponent"]
    if len(set(x)) != 10 or len(x) != 10 or not isclose(fmean(b), ref["mean"], abs_tol=1e-12):
        raise ValueError(f"Unexpected preparation data for {arm} at {time}")
    return x, b


def plot(audit, models):
    ink = "#162c42"
    plt.rcParams.update({"font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "axes.edgecolor": "#c8d2da", "axes.spines.right": False,
                         "axes.spines.top": False, "xtick.color": ink, "ytick.color": ink})
    fig, panels = plt.subplots(1, 2, figsize=(10, 4.9), sharey=True)
    fig.subplots_adjust(left=.095, bottom=.26, top=.765, right=.965, wspace=.12)
    fig.text(.037, .921, "Spin fluctuations under changes in thermal occupation",
             fontsize=16, fontweight="bold")
    for ax, (t, title) in zip(panels, HORIZONS, strict=True):
        b = models[t]["both"]["b"]
        ax.set_title(title, fontsize=12, fontweight="bold", loc="left", pad=10)
        ax.set_title(f"Frozen b = {b:.3f}", fontsize=10, loc="right", pad=10)
        ax.set(xlim=(0, 1.2), ylim=(.225, .665), xlabel="Detuning (MHz)")
        ax.tick_params(length=0, pad=5)
        ax.set_yticks([.25, .35, .45, .55, .65])
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e2e8ec")
        ax.axhline(b, ls=(0, (4, 3)), lw=1.5, color=ink, zorder=1, label="Frozen exponent")
        for arm, label, colour, marker in ARMS:
            x, y = series(audit, arm, t)
            ax.plot(x, y, marker=marker, ms=5.8, color=colour, lw=1.6, markeredgecolor="white",
                    markeredgewidth=.65, label=label)
    panels[0].set_ylabel("Implied preparation exponent", labelpad=8)
    handles, labels = panels[0].get_legend_handles_labels()
    fig.legend(handles[1:]+handles[:1], labels[1:]+labels[:1], loc="lower center",
               bbox_to_anchor=(.5, .08), ncol=4, frameon=False, handlelength=2.5)
    fig.text(.037, .037, "Each point gives −Δ log SD / Δ log B relative to the nominal preparation "
             "at the same detuning. All mode means scale together.", fontsize=9, color="#475d70")
    return fig


if __name__ == "__main__":
    folder = ROOT / "results/fig4prep"
    data = json.loads((folder / "audit.json").read_bytes())
    models = json.loads((folder / "frozen.json").read_bytes())["models"]
    plot(data, models).savefig(sys.argv[1], dpi=160, metadata={"Software": None})
