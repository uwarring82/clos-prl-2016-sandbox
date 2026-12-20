# SPDX-License-Identifier: MIT
"""Render within-ion fits from the archived Fig. 4(b) score and fine boxes."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[2] / "results/fig4time"
INK, MUTED, GRID = "#112e40", "#426073", "#dce6eb"
BLUE, ORANGE = "#006989", "#b74719"


def main(dest):
    report = json.loads((ROOT / "score.json").read_bytes())
    rows = [json.loads((ROOT / "runs" / name).read_bytes())["result"]
            for name in sorted(report["records"])]
    rows = [r for r in rows if r["nc"] == {1: 30, 2: 22, 3: 12, 4: 6}[r["n"]]]
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": MUTED, "font.size": 11,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, axes = plt.subplots(1, 2, figsize=(11, 6), sharex=True, sharey=True)
    fig.subplots_adjust(left=.085, right=.97, top=.73, bottom=.22, wspace=.1)
    fig.text(.028, .925, "Spin fluctuations at fixed ion count", weight="bold", fontsize=19)
    fig.text(.028, .865, "Each segment connects one setting at two observation times. "
             "Dashed lines mark the fitted slopes.", color=MUTED)
    for ax, last, key in zip(axes, (3, 4), ("tier1", "tier2_including_four"), strict=True):
        tier = report[key]
        slopes = tier["component_infinite_slopes"]["primary"]["ion_intercepts"]
        data = np.array([[r["n"], r["d_component_inf"], r["windows"][1]["sd"]["20"], r["sd_inf"]]
                         for r in rows if r["n"] <= last])
        values = np.log(data[:, 1:])
        for n in range(1, last+1):
            mask = data[:, 0] == n
            values[mask] -= values[mask].mean(axis=0)
        x, y12, yinf = values.T
        ax.set_title(f"1–{last} ions   ·   {len(x)} settings", loc="left", fontsize=13,
                     pad=12, weight="bold")
        ax.spines[:].set_visible(False)
        ax.axhline(0, color=GRID)
        ax.axvline(0, color=GRID)
        ax.vlines(x, y12, yinf, color="#a8bdc6", lw=1.2)
        extent = np.array([x.min(), x.max()])
        for y, k, color, marker in ((yinf, "p_inf", BLUE, "s"), (y12, "p12", ORANGE, "o")):
            ax.scatter(x, y, color=color, marker=marker, edgecolor="white", lw=.65, s=35, zorder=4)
            ax.plot(extent, -slopes[k]*extent, color=color, lw=2, linestyle="--")
        ax.tick_params(length=0, pad=5)
        ax.text(.0, -.26, f"p (∞) = {slopes['p_inf']:.4f}", color=BLUE, transform=ax.transAxes)
        ax.text(.48, -.26, f"p (12 periods) = {slopes['p12']:.4f}", color=ORANGE, transform=ax.transAxes)
    axes[0].set_ylabel("Centred log spin SD", labelpad=8)
    fig.text(.53, .125, "Centred log component dimension at infinite time", color=MUTED, ha="center")
    fig.text(.028, .045, "Group means removed in log space. Slope = −p. Higher cutoffs, "
             "20 intervals per period. Four ions at cutoff 6 test box sensitivity.", color=MUTED, fontsize=10)
    legend = [Line2D([], [], color=c, lw=0, marker=m, label=s, markersize=7) for c, m, s in
              [(BLUE, "s", "Infinite time"), (ORANGE, "o", "Periods 1–13")]]
    fig.legend(handles=legend, loc="upper right", ncol=2, frameon=False, bbox_to_anchor=(.98, .98))
    fig.savefig(dest, dpi=160, metadata={"Software": None})


if __name__ == "__main__":
    main(sys.argv[1])
