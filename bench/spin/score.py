# SPDX-License-Identifier: MIT
"""Score one-ion outputs without fitting and render common and native-grid residuals."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
CASES = ("zero", "plus", "minus")
NATIVE = ("archive", "measured")
INK, SLATE, SEA, RUST, PURPLE = "#172D40", "#526779", "#007968", "#BB491B", "#6443AC"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def stats(x, y, ref):
    t, y, ref = (np.array(a, dtype=float) for a in (x, y, ref))
    if (t.ndim != 1 or t.shape != y.shape or t.shape != ref.shape or not len(t)
            or not np.isfinite([t, y, ref]).all() or not np.all(np.diff(t)>0)):
        raise ValueError("Incomplete, unordered or nonfinite trace")
    delta = y-ref
    i = int(np.argmax(abs(delta)))
    return dict(n=len(t), rms=float(np.sqrt(np.mean(delta**2))),
                max_abs=float(abs(delta[i])), peak_x=float(t[i]),
                signed=delta.tolist())


def evaluate(ref, traces):
    results = {}
    for method, trace in traces.items():
        scores = {key: stats(ref["x"], trace[key], ref[key]) for key in CASES}
        for key in CASES:
            scores[key]["outside_physical_range"] = int(np.sum(np.abs(trace[key]) > 1+1e-10))
        scores["signed_contrast"] = stats(ref["x"], np.subtract(trace["plus"], trace["minus"]),
                                          np.subtract(ref["plus"], ref["minus"]))
        scores["within_ed_tolerance"] = max(scores[k]["max_abs"] for k in CASES) <= 0.003
        results[method] = scores
    for series in NATIVE:
        x = np.asarray(ref[series+"_x"])
        stored = np.asarray(ref[series+"_z"])
        values = {method: trace[series] for method, trace in traces.items()}
        values.update(nominal=ref[series+"_ed"], replay=ref["replay_"+series])
        masks = {"all": x>=0, "window": (x>=0)&(x<=13)}
        if series == "measured":
            masks["published_comparison"] = (x>=1)&(x<=13)
        results[series] = {}
        for label, y in values.items():
            results[series][label] = {
                name: stats(x[m], np.asarray(y)[m], stored[m]) for name, m in masks.items()}
        for label in traces:
            results[label][series+"_vs_ed"] = stats(x, values[label], values["nominal"])
    return results


def draw(out, ref, traces):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    colors = {"niba": RUST, "tree": SEA, "tempo": PURPLE}
    labels = {"niba":"NIBA", "tree":"Julia tree TDVP", "tempo":"TEMPO"}
    plt.rcParams.update({"font.size":10.2, "text.color":INK, "axes.labelcolor":INK,
                         "axes.edgecolor":"#b3c2c8", "xtick.color":SLATE,
                         "ytick.color":SLATE, "axes.spines.right":False,
                         "axes.spines.top":False, "font.family":"DejaVu Sans"})
    def setup(ax):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e1e9ed", linewidth=.7)
        ax.axhline(0, color="#95a9b5", linewidth=.8)
        ax.tick_params(length=3, width=.6)
    def write(fig, name):
        fig.savefig(out/name, dpi=154, metadata={"Software":None})
        plt.close(fig)
    def legend(fig, native=False):
        items = [Line2D([],[], color=INK, label="Dense ED", lw=1.6)]
        if native:
            items.extend([Line2D([],[], color=PURPLE, label="Historical replay", lw=1.4),
                          Line2D([],[], color=SLATE, marker="o", markersize=4, lw=0,
                                 label="Stored values")])
        items.extend(Line2D([],[], color=colors[k], label=labels[k], lw=1.8,
                            ls="--" if k=="tree" else "-") for k in traces)
        fig.legend(handles=items, loc="upper left", bbox_to_anchor=(.05,.925),
                   ncol=len(items), frameon=False, handlelength=2.3, columnspacing=2)
    tree_panel = "tree" in traces
    heights = [1.45,1,.85] if tree_panel else [1.45,1]
    fig, grid = plt.subplots(len(heights), 3, figsize=(14.5,8.5 if tree_panel else 6.45),
                             sharex="col", sharey="row", gridspec_kw={"height_ratios":heights})
    fig.subplots_adjust(left=.065, right=.985, bottom=.14, top=.77, hspace=.16, wspace=.105)
    fig.text(.055,.939,"One ion  /  Signed detuning test", fontsize=18, weight="bold")
    legend(fig)
    x = np.asarray(ref["x"])
    for col, key in enumerate(CASES):
        a,b = grid[:2,col]
        for ax in grid[:,col]:
            setup(ax)
            ax.set_xlim(0,13)
            ax.set_xticks([0,2,4,6,8,10,12])
        a.axhspan(-1,1,color="#f2f6f7", zorder=-1)
        a.set_title(["0 MHz","+0.700 MHz","−0.700 MHz"][col], loc="left",
                    fontsize=12, weight="bold")
        a.plot(x,ref[key],color=INK,lw=1.6)
        for k, trace in traces.items():
            a.plot(x,trace[key], color=colors[k], lw=1.4, ls="--" if k=="tree" else "-")
            err = np.subtract(trace[key], ref[key])
            if k=="tree":
                grid[2,col].plot(x,err*1e6,lw=1.35,color=colors[k])
            else:
                b.plot(x,err,lw=1.35,color=colors[k])
        grid[-1,col].set_xlabel("Bare Rabi periods")
    grid[0,0].set_ylabel("Spin expectation  ⟨σz⟩")
    grid[1,0].set_ylabel("NIBA − ED")
    if tree_panel:
        grid[2,0].set_ylabel("Tree − ED  (×10⁻⁶)")
    fig.text(.055,.031,"Shading marks the physical range [−1, 1]. All 131 samples are shown. The bottom row resolves differences on the scale of one part per million." if tree_panel else "All 131 samples are shown.",color=SLATE)
    write(fig, "signed.png")
    fig,grid=plt.subplots(2,2,figsize=(14.5,7.15), sharex="col",sharey="row",
                         gridspec_kw={"height_ratios":[1.5,1]})
    fig.subplots_adjust(left=.065,right=.985,bottom=.135,top=.785,hspace=.16,wspace=.09)
    fig.text(.055,.94,"One ion  /  Zero-detuning archive and measurements",fontsize=18,weight="bold")
    legend(fig,True)
    for col,key in enumerate(NATIVE):
        a,b = grid[:2,col]
        for ax in grid[:,col]:
            setup(ax)
            ax.set_xlim(-.34,14.95)
        a.set_title(["201 historical numerical values","100 measurements · 99 forward times"][col],
                    loc="left",weight="bold",fontsize=12)
        x,z=np.asarray(ref[key+"_x"]), np.asarray(ref[key+"_z"])
        if key=="measured":
            a.errorbar(x,z,yerr=ref["measured_error"],fmt="o",ms=2.8,lw=.8,
                       color=SLATE,alpha=.84,zorder=6)
            a.errorbar(*ref["prezero"][0],fmt="o",ms=5,mfc="white",color=SLATE,zorder=7)
        else:
            a.scatter(x,z,s=6,color=SLATE,alpha=.6,zorder=6)
        curves=[(ref[key+"_ed"], INK, "-"),(ref["replay_"+key], PURPLE, "-")]
        curves.extend((t[key],colors[k],"--" if k=="tree" else "-") for k,t in traces.items())
        for y,c,ls in curves:
            a.plot(x,y,color=c,lw=1.35,ls=ls)
            b.plot(x,y-z,color=c,lw=1.25,ls=ls)
        b.set_xlabel("Bare Rabi periods")
    grid[0,0].set_ylabel("Spin expectation  ⟨σz⟩")
    grid[1,0].set_ylabel("Prediction − stored value")
    fig.text(.055,.027,"Native time grids. The open marker precedes zero and is excluded from residuals. Error bars reproduce the archived column.",color=SLATE)
    write(fig,"native.png")


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    refpath = HERE/"reference/stage0.json"
    files = {m: HERE/m/"trace.json" for m in sys.argv[2:]}
    if not files:
        raise SystemExit("Pass output folder and one or more complete method names")
    ref = json.loads(refpath.read_text())
    traces = {m: json.loads(path.read_text()) for m,path in files.items()}
    result = evaluate(ref, traces)
    result["input_sha256"] = {str(f.relative_to(HERE)):digest(f)
                              for f in [refpath, *files.values(), Path(__file__).resolve()]}
    (out/"scores.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")
    draw(out, ref, traces)


if __name__ == "__main__":
    main()
