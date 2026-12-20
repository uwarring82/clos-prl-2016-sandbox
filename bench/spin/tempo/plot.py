# SPDX-License-Identifier: MIT
"""Illustrate why a partial TEMPO computation cannot be used for a pass."""
from pathlib import Path
import json
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def draw(path):
    dark, blue, orange = "#172D40", "#007968", "#BB491B"
    plt.rcParams.update({"font.size":10.2,"text.color":dark,"axes.labelcolor":dark,
                         "axes.edgecolor":"#b3c2c8","xtick.color":"#526779",
                         "ytick.color":"#526779","axes.spines.right":False,
                         "axes.spines.top":False})
    fig,axes = plt.subplots(2,2,figsize=(11.8,7.3),sharex="col",gridspec_kw={"hspace":.14})
    fig.subplots_adjust(left=.085,right=.97,top=.765,bottom=.158,wspace=.18)
    fig.text(.073,.93,"Full-memory OQuPy  /  Work completed before the resource stop",
             fontsize=16,weight="bold")
    fig.text(.073,.877,"One ion   ·   0 MHz detuning   ·   0.04 µs steps   ·   relative SVD tolerance 10⁻⁶   ·   504 steps requested",
             color="#526779")
    for j,(method,title,color) in enumerate([("direct","Direct TEMPO",blue),("pt","PT-TEMPO",orange)]):
        a,b = axes[:,j]
        a.set_title(title,loc="left",weight="bold")
        for ax in (a,b):
            ax.grid(axis="y",color="#e1e9ed")
            ax.set_axisbelow(True)
        for tag,style in [("large","-"),("zero_04_6","--")]:
            data=json.loads((HERE/f"{method}_{tag}.json").read_text())
            x,rank,rss,wall=np.asarray(data["progress"]).T
            for ax,vals in ((a,rank),(b,rss/1024)):
                line=color if tag=="large" else "#667283"
                ax.plot(x,vals,style,lw=1.85,color=line,
                        label=f'{data["rss_limit_MiB"]/1024:g} GiB internal limit')
                ax.scatter(x[-1],vals[-1],s=28,c=line,zorder=3)
        for ax in (a,b):
            ax.set_ylim(bottom=0)
        b.set_xlabel("Completed time step" if j==0 else "Completed construction sweep")
        a.legend(frameon=False, loc="upper left", fontsize=9)
    axes[0,0].set_ylabel("Largest compressed bond")
    axes[1,0].set_ylabel("Peak process RSS (GiB)")
    fig.text(.075,.043,"Only saved sweeps are shown. The additional PT watchdog stopped the retry at 3.50 GiB after its last checkpoint.",
             color="#526779")
    fig.savefig(path,dpi=160,metadata={"Software":None})
    plt.close(fig)


if __name__=="__main__":
    draw(sys.argv[1])
