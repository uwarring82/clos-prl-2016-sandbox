# SPDX-License-Identifier: MIT
"""Render the signed cutoff increments and fixed-preparation split."""
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2] / "results/fig4return"
INK, MUTED, GRID = "#112e40", "#426073", "#dce6eb"
BLUE, ORANGE = "#006989", "#b74719"
KINDS = ("component", "mixed")
TIMES = ("6", "12", "24", "inf")


def main(out):
    report = json.loads((ROOT / "score.json").read_bytes())
    dets = sorted({r["detuning_MHz"] for r in report["rows"]})
    cells = {(r["kind"], r["nc"], r["duration"], r["detuning_MHz"]): r
             for r in report["rows"]}
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": MUTED, "font.size": 11,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, axes = plt.subplots(2, 1, figsize=(11, 8))
    fig.subplots_adjust(left=.16, right=.97, top=.825, bottom=.105, hspace=.42)
    fig.text(.028, .938, "Effective dimension as the four-ion box grows", weight="bold", fontsize=18)
    fig.text(.028, .893, "Signed change, % of the higher-cutoff value. Teal cells meet the 0.5% criterion. "
             "Stability requires both steps.", color=MUTED)
    for ax, kind in zip(axes, KINDS, strict=True):
        ax.set_title(kind.capitalize() + " dimension", loc="left", fontsize=13, pad=10, weight="bold")
        ax.set_xlim(-.5, len(dets)-.5)
        ax.set_ylim(7.7, -.5)
        ax.set_xticks(range(len(dets)), [f"{d:.2f}" for d in dets])
        ys = []
        for i, t in enumerate(TIMES):
            for nc in (7, 8):
                y = i*2.08+(nc-7)
                ys.append(y)
                for x, d in enumerate(dets):
                    cell = cells[kind, nc, t, d]
                    val = 100*cell["change"]
                    background, color = (("#c7eee8", "#064b49") if cell["pass"]
                                         else ("#fce9d9", "#803513"))
                    ax.add_patch(Rectangle((x-.49, y-.47), .98, .94, fc=background))
                    label = f"{val:+.3f}".replace("-", "−") if abs(val) >= .0005 else "≈0"
                    ax.text(x, y, label, ha="center", va="center", color=color, fontsize=10)
            ax.text(-1.28, i*2.08+.5, "∞" if t == "inf" else f"T={t}",
                    weight="bold", ha="right", va="center", fontsize=10)
        ax.set_yticks(ys, ["6→7", "7→8"]*4)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
    axes[1].set_xlabel("Detuning (MHz)", labelpad=8)
    fig.savefig(out / "increments.png", dpi=160, metadata={"Software": None})
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True)
    fig.subplots_adjust(left=.08, right=.97, top=.79, bottom=.135, hspace=.40, wspace=.21)
    fig.text(.025, .924, "Where the 7→8 change comes from", weight="bold", fontsize=18)
    styles = [("evolution", "Dynamics at fixed preparation", BLUE, "s"),
              ("ensemble", "Change in preparation", ORANGE, "o"),
              ("change", "Total", INK, "D")]
    fig.legend(handles=[Line2D([], [], color=c, marker=m, label=title, lw=1.2)
                        for _, title, c, m in styles], loc="upper left", bbox_to_anchor=(.015, .895),
               ncol=3, frameon=False)
    for row, kind in enumerate(KINDS):
        for col, t in enumerate(("12", "inf")):
            ax = axes[row, col]
            ax.set_title(kind.capitalize()+"   ·   "+("Periods 1–13" if t == "12" else "Infinite time"),
                         loc="left", weight="bold", fontsize=12, pad=7)
            ax.axhspan(-.5, .5, color="#eaf4f2")
            ax.axhline(0, color="#9ab4bd", lw=1)
            for field, _, color, marker in styles:
                values = [100*cells[kind, 8, t, d][field] for d in dets]
                ax.plot(dets, values, color=color, lw=1.15, marker=marker, markersize=5,
                        markeredgecolor="white", markeredgewidth=.55)
            ax.set_xticks([.2*i for i in range(9)])
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=5)
            if col == 0:
                ax.set_ylabel("Signed change (%)")
    fig.text(.52, .059, "Detuning (MHz)     ·     Shaded band ±0.5%     ·     All terms use the same denominator",
             ha="center", color=MUTED)
    fig.savefig(out / "split.png", dpi=160, metadata={"Software": None})
    plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
