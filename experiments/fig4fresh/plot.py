# SPDX-License-Identifier: MIT
"""Plot the frozen high-box forecasts beside spin fluctuations after scoring."""
from pathlib import Path
import json
from math import exp
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from predict import DATA, record


def figure():
    forecasts = json.loads((DATA / "predictions.json").read_bytes())
    ink = "#162c42"
    plt.rcParams.update({"text.color": ink, "axes.labelcolor": ink, "axes.edgecolor": "#c8d2da",
                         "axes.spines.right": False, "axes.spines.top": False, "font.size": 10,
                         "xtick.color": ink, "ytick.color": ink, "axes.titleweight": "bold"})
    fig, panels = plt.subplots(2, 2, figsize=(10, 6.6), sharex="col")
    fig.subplots_adjust(left=.105, bottom=.125, right=.965, top=.80, hspace=.34, wspace=.23)
    fig.text(.055, .94, "Thermal spin fluctuations at 20 held-out detunings", fontsize=17,
             fontweight="bold")
    for col, n in enumerate((2, 3)):
        rows = [r for r in forecasts if r["n"] == n]
        x = [r["detuning_MHz"] for r in rows]
        measured = [record(DATA / "runs", "t", n, r["j"], r["detuning_MHz"])[0]["high"] for r in rows]
        for i, t in enumerate(("inf", "12")):
            ax = panels[i, col]
            ax.set_title(f"{n} ions   /   " + ("Infinite time" if i == 0 else "12 periods"),
                         fontsize=11, loc="left")
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#e5ebee")
            ax.tick_params(length=0, pad=6)
            ax.margins(y=.16)
            if col == 0:
                ax.set_ylabel("Spin SD")
            if i == 1:
                ax.set_xlabel("Detuning (MHz)")
            y = [r[t]["sd"] for r in measured]
            ax.plot(x, y, "o", ms=5, zorder=4, color=ink, label="Dense ED")
            for key, name, colour, style in (
                    ("mixed_within", "Mixed", "#007c76", "-"),
                    ("component_within", "Component", "#c45a21", "--"),
                    ("interpolate", "Detuning interpolation", "#78899d", ":")):
                z = [exp(r["log_sd"]["high"][t][key]) for r in rows]
                ax.plot(x, z, ls=style, lw=2, color=colour, label=name)
    fig.legend(*panels[0, 0].get_legend_handles_labels(), loc="upper left",
               bbox_to_anchor=(.046, .917), frameon=False, handlelength=3, ncol=4)
    fig.text(.055, .025, "Separate intercepts by ion count. Lines join forecasts at the test points. "
             "All values use original thermal weights.", fontsize=9, color="#475d70")
    return fig


if __name__ == "__main__":
    figure().savefig(sys.argv[1], dpi=160, metadata={"Software": None})
