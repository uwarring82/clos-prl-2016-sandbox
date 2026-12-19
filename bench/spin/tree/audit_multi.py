# SPDX-License-Identifier: MIT
"""Reproduce the two primary scores and the separate rank-limited diagnostics."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import argparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check1
import replay_check
import terminal
from check import read, errors
from paired import paired


def require(condition, label):
    if not condition:
        raise ValueError(f"Unexpected result or missing record for {label}")


def audit():
    for job in read(HERE / "hosted.json").values():
        for name,digest in job["output_sha256"].items():
            path = (HERE.parents[2] / name).resolve()
            require(path.is_relative_to(HERE) and sha256(path.read_bytes()).hexdigest()==digest, name)
    for n in (2,3):
        report, trace = check1.verify(n)
        require(report == read(HERE / f"report{n}.json"), f"score for N={n}")
        require(paired(n) == read(HERE / f"paired{n}.json"), f"paired data for N={n}")
        require(report["passed"] == (n == 2), f"stage decision for N={n}")
        if n == 2:
            require(trace == read(HERE / "trace2.json"), "selected two-ion traces")
    require(report["settings"]["zero"]["initial_caps"] == list(check1.CAPS), "rank sweep")
    require(report["settings"]["zero"]["status"] == "incomplete", "primary status")
    main = report["settings"]["zero"]
    delta = main["comparisons"]["cap"]["max_abs"]
    require(delta > 0.001 and main["vs_ed"]["max_abs"] <= 0.003, "terminal limits")
    replay = replay_check.summarize()
    require(replay == read(HERE / "replay3" / "summary.json"), "paired replay")
    diag = terminal.summarize(3,"zero")
    require(diag == read(HERE / "terminal3_zero.json"), "diagnostic summary")
    require(diag["rank_change"] == delta, "rank increment")
    ref = read(HERE.parent / "reference" / "n3.json")
    rows = check1.load_rows(3)
    z = rows[main["id"]]["z"]
    controls = {"rank":rows[main["comparisons"]["cap"]["id"]]["z"]}
    for name in ("step", "cutoff", "shape"):
        c = diag["controls"][name]
        require(c["status"] == "diagnostic", name)
        controls[name] = read(HERE / "diagnostics3" / (c["id"]+".json"))["z"]
    x = ref["x"]
    def describe(other):
        diff = [u-v for u,v in zip(z,other,strict=True)]
        return dict(**errors(z,other,x), signed_primary_minus_other=diff,
                    max_to_6_5=max(abs(t) for t in diff[:66]),
                    max_from_9=max(abs(t) for t in diff[90:]))
    return dict(x=x, primary=main["id"], vs_ed=describe(ref["zero"]),
                controls={k:describe(v) for k,v in controls.items()})


def plot(doc, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    from plot_multi import MUTED, INK
    fig, grid = plt.subplots(2,2,figsize=(12,6.65),sharex=True)
    fig.subplots_adjust(left=.085,right=.97,top=.785,bottom=.158,wspace=.25,hspace=.38)
    fig.text(.08,.91,"Three ions   /   How much does each change move the spin trace?",
             weight="bold",fontsize=16,color=INK)
    titles = dict(rank="Cap 64 minus cap 48",step="Step 0.05 minus 0.10 periods",
                  cutoff="Selected cutoffs minus lower cutoffs",shape="Primary grouping minus frequency grouping")
    for ax,key in zip(grid.flat, titles, strict=True):
        info = doc["controls"][key]
        color = "#006D65" if key != "shape" else "#8545A3"
        z = np.asarray(info["signed_primary_minus_other"])*1000
        peak = int(abs(z).argmax())
        scale = max(1.45,1.3*abs(z[peak]))
        ax.set_ylim(-scale,scale)
        ax.set_title(titles[key],fontsize=11.2,weight="bold",color=INK,pad=8)
        ax.axhline(0,color="#b2c3cf",lw=.8)
        if key != "shape":
            for y in (-1,1):
                ax.axhline(y,color=MUTED,lw=.9,ls="--")
        ax.plot(doc["x"],z,lw=1.5,color=color)
        ax.scatter(info["peak_x"],z[peak],color=color,s=22)
        ax.text(.03,.89,f'Maximum  {info["max_abs"]:.6f}',transform=ax.transAxes,
                color=color,fontsize=10,bbox=dict(facecolor="white",edgecolor="none",pad=1.5))
        ax.spines[["right","top"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color("#BDCED5")
        ax.tick_params(colors=MUTED,labelsize=9.5)
        ax.set_xlim(0,13)
        ax.set_xticks([0,2,4,6,8,10,12,13])
    for ax in grid[-1]:
        ax.set_xlabel("Bare Rabi periods",color=MUTED)
    for ax in grid[:,0]:
        ax.set_ylabel("Spin difference × 10³",color=MUTED)
    fig.text(.08,.035,"Axes vary by panel. Dashed lines mark ±0.001. The alternate grouping is diagnostic. The cap comparison crosses hosts.",
             fontsize=10,color=MUTED)
    fig.savefig(path,dpi=150,metadata={"Software":None})
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plot",type=Path)
    opt=p.parse_args()
    doc=audit()
    if opt.plot:
        plot(doc,opt.plot)
    print(json.dumps(doc,indent=1,allow_nan=False))
