# SPDX-License-Identifier: MIT
"""Render the signed stage-1 comparisons at the highest primary cap available."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check1
from check import read

INK = "#162B3C"
MUTED = "#536B7D"
STYLES = {"zero":("0 MHz","#007A70"),"plus":("+0.700 MHz","#B34F18"),
          "minus":("−0.700 MHz","#6D42AD")}


def plot(n,path):
    ref = read(HERE.parent/"reference"/f"n{n}.json")
    report, _ = check1.verify(n)
    rows = check1.load_rows(n)
    signs = list(ref["detuning_MHz"])
    x = np.asarray(ref["x"])
    plt.rcParams.update({"font.size":10.8, "text.color":INK, "axes.labelcolor":INK,
                         "axes.edgecolor":"#b3c2c8", "xtick.color":MUTED,
                         "ytick.color":MUTED, "axes.spines.right":False,
                         "axes.spines.top":False, "font.family":"DejaVu Sans"})
    fig = plt.figure(figsize=(12.7,7.35))
    grid = fig.add_gridspec(2,2,left=.082,right=.97,top=.785,bottom=.158,wspace=.31,hspace=.38)
    a,b,c,d = [fig.add_subplot(g) for g in grid]
    for ax in (a,b,c,d):
        ax.grid(axis="y",color="#e2e8ee",lw=.8)
        ax.set_axisbelow(True)
    fig.text(.078,.91,("Two" if n==2 else "Three")+" ions  /  Julia tree TDVP",weight="bold",fontsize=17)
    cases = report["settings"]
    for sign in signs:
        label,color = STYLES[sign]
        item = cases[sign]
        chosen = rows[item["id"]]
        z = np.asarray(chosen["z"])
        a.plot(x,z-ref[sign],color=color,lw=1.2,label=label)
        low,high=check1.BASE[n],chosen["cap"]
        caps,errors,changes,times=[],[],[],[]
        prev = None
        for row in sorted(rows.values(),key=lambda r:r["cap"]):
            if (row["detuning_MHz"]!=ref["detuning_MHz"][sign] or row["shape"]!="primary"
                    or tuple(row["cutoffs"])!=tuple(low) or row["step_periods"]!=0.05):
                continue
            y=np.asarray(row["z"])
            caps.append(row["cap"])
            errors.append(np.max(abs(y-ref[sign])))
            times.append(row["seconds"])
            if prev is not None:
                changes.append(np.max(abs(y-prev)))
            prev=y
        for ax,xx,yy in ((b,caps,errors),(c,caps[1:],changes),(d,caps,times)):
            if n==3 and ax is d:
                ax.plot(xx[:-1], yy[:-1], marker="o", ms=5,color=color,lw=1.6)
                ax.scatter(xx[-1],yy[-1],marker="D",s=40,color="#B34F18")
                ax.text(.05,.81,"Diamond = restarted on Intel Xeon",color="#92401C",
                        transform=ax.transAxes,fontsize=9.7)
            else:
                ax.plot(xx,yy,marker="o",ms=5,color=color,lw=1.6,label=label)
            ax.set_xticks(caps)
            ax.set_xlabel("Bond cap")
    a.set(xlim=(0,13),xlabel="Bare Rabi periods",ylabel="Tree − ED")
    a.ticklabel_format(axis='y', style='sci',scilimits=(-3,3),useMathText=True)
    b.set(yscale="log",ylabel="Maximum error vs ED")
    c.set(yscale="log",ylabel="Maximum change")
    d.set(ylabel="Wall time (s)")
    for ax,limit in [(b,.003),(c,.001)]:
        ax.axhline(limit,ls="--",color=MUTED,lw=1)
        ax.text(.99,limit,f" {limit:g}",ha="right",va="bottom",fontsize=9,color=MUTED,
                transform=ax.get_yaxis_transform(),bbox=dict(facecolor="white",edgecolor="none",pad=1))
    fig.legend(*a.get_legend_handles_labels(),loc="upper right",
               bbox_to_anchor=(.975,.95),frameon=False,ncol=len(signs))
    titles=["Final residual on the primary tree","Accuracy over 131 samples",
            "Change from the preceding bond cap","Time per trace on the shared host" if n==2 else "Time per trace on two different hosts"]
    for ax,title in zip((a,b,c,d),titles):
        ax.set_title(title,loc="center",fontsize=11.2,weight="bold",pad=10)
    foot = ("Rank sweeps use 0.05 periods per step. Dashed lines mark the protocol thresholds. The first run includes compilation." if n==2 else
            "Primary tree, step 0.05 periods. Dashed lines mark the limits. Caps 10 and 64 include compilation. Other points used a warm AMD process.")
    fig.text(.079,.033,foot,
             color=MUTED,fontsize=10)
    fig.savefig(path,dpi=154,metadata={"Software":None})
    plt.close(fig)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",type=int,choices=[2,3])
    p.add_argument("path",type=Path)
    opt=p.parse_args()
    plot(opt.n,opt.path)
