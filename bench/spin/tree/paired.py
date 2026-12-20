# SPDX-License-Identifier: MIT
"""Save paired traces and differences on the 131-point stage-1 grids."""
import argparse
import json
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check1
from check import read, errors
from plot_multi import STYLES, INK, MUTED


def paired(n):
    rows = check1.load_rows(n)
    report, _ = check1.verify(n, rows)
    ref = read(HERE.parent/"reference"/f"n{n}.json")
    pairs = {}
    for sign, info in report["settings"].items():
        pairs[sign] = [ref[sign], rows[info["id"]]["z"]]
    if n == 2:
        pairs["contrast"] = np.subtract(pairs["plus"], pairs["minus"]).tolist()
    record = dict(N=n, x=ref["x"], passed=report["passed"],
                  selected={s:v["id"] for s,v in report["settings"].items()}, pairs={})
    for sign, (ed, tree) in pairs.items():
        record["pairs"][sign] = dict(ed=ed, tree=tree, tree_minus_ed=np.subtract(tree,ed).tolist(),
                                     **errors(tree,ed,record["x"]))
    return record


def plot(record, path):
    n = record["N"]
    x = record["x"]
    count = len(record["pairs"])
    fig, grid = plt.subplots(count,2,figsize=(12,1.9*count+1.6),squeeze=False,
                             gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.094, right=.97, top=1-.9/(count*1.9+1.6),
                        bottom=.65/(count*1.9+1.6),wspace=.22,hspace=.35)
    title = f"{n} ions   /   Selected primary tree" + ("" if record["passed"] else "   /   Unresolved")
    fig.text(.09,1-.38/(count*1.9+1.6),title,color=INK,weight="bold",fontsize=15)
    for (a,b), (sign,p) in zip(grid,record["pairs"].items(),strict=True):
        label,color = STYLES.get(sign,("Plus − minus","#26549C"))
        a.plot(x,p["ed"],color=INK,lw=1.5,label="Dense ED")
        a.plot(x,p["tree"],ls="none",marker="o",mfc="white",mec=color,ms=3,
               label="Julia tree")
        a.set_ylabel(label,fontsize=10,color=color,weight="bold")
        b.axhline(0,color="#96AAB3",lw=.9)
        b.plot(x,p["tree_minus_ed"],lw=1.35,color=color)
        b.ticklabel_format(axis="y",style="sci",scilimits=(-2,2),useMathText=True)
        for ax in (a,b):
            ax.set_xlim(0,13)
            ax.set_xticks([0,2,4,6,8,10,12,13])
            ax.spines[["right","top"]].set_visible(False)
            ax.spines[["left","bottom"]].set_color("#BDCED5")
            ax.tick_params(colors=MUTED,labelsize=9)
            ax.grid(axis="y",lw=.6,color="#e1e9ed")
            ax.set_axisbelow(True)
    for ax, label in zip(grid[0], ["Spin expectation or signed difference" if n==2 else "Spin expectation",
                                  "Julia tree − dense ED"]):
        ax.set_title(label,fontsize=11,color=INK,weight="bold")
    for ax in grid[-1]:
        ax.set_xlabel("Bare Rabi periods",color=MUTED)
    fig.legend(*grid[0,0].get_legend_handles_labels(),loc="upper right",frameon=False,
               bbox_to_anchor=(.975,1-.073/(count*1.9+1.6)),ncol=2)
    fig.savefig(path,dpi=145,metadata={"Software":None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",type=int,choices=[2,3])
    p.add_argument("output",type=Path)
    opt = p.parse_args()
    rec = paired(opt.n)
    opt.output.with_suffix(".json").write_text(json.dumps(rec,indent=1,allow_nan=False)+"\n")
    plot(rec,opt.output.with_suffix(".png"))
