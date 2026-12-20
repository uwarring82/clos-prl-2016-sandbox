# SPDX-License-Identifier: MIT
"""Compare the fixed-step cap-96 MPS references to cap 64 and typicality."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1] / "methods" / "results"
ROOT = HERE.parents[2]
PLAN = ROOT / "notes" / "2026-12-19-spin-benchmark-plan.md"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def metrics(x, diff):
    peak = int(abs(diff).argmax())
    return dict(max_abs=float(abs(diff[peak])), peak_x=float(x[peak]),
                rms=float(np.mean(diff**2)**0.5),
                max_to_6_5=float(max(abs(diff[x <= 6.5]))),
                max_from_9=float(max(abs(diff[x >= 9]))),
                first_above_0_001=next((float(t) for t,d in zip(x,diff,strict=True)
                                        if abs(d)>0.001), None),
                signed=diff.tolist())


def validate(d, n, cap, source, ref, x):
    if (d["N"] != n or d["source_sha256"] != digest(source) or d["source"] != source.name
            or d["cap_per_spin"] != cap or d["substeps"] != 2 or d["tol"] != 1e-12
            or d["cutoffs"] != ref["cutoffs"] or d["reference"] != "typical_converged"
            or d["blas_threads"] != "1" or d["stats"]["peak_bond"] > cap):
        raise ValueError("Incompatible reference settings")
    if not (len(d["sz"]) == len(d["norm2"]) == len(x) and
            np.isfinite([d["sz"], d["norm2"]]).all()):
        raise ValueError("Incomplete trajectory")
    z, norm = np.asarray(d["sz"]), np.asarray(d["norm2"])
    dif = metrics(x, z - ref["sz"])
    pairs = [(z[0], 1), (norm[0], 1), (d["max_gap"], dif["max_abs"]),
             (d["rms_gap"], dif["rms"]), (d["peak_period"], dif["peak_x"]),
             (d["max_norm2_drift"], max(abs(norm - 1)))]
    if not all(abs(a - b) < 1e-12 for a, b in pairs):
        raise ValueError("Inconsistent record or initial state")


def compare(n):
    source = DATA / f"n{n}.json"
    archived = DATA / "mps" / f"n{n}_64_2.json"
    frozen = PLAN.read_text().splitlines()
    for p in (source, archived):
        if f"{digest(p)}  {p.relative_to(ROOT).as_posix()}" not in frozen:
            raise ValueError("Frozen input changed")
    doc = json.loads(source.read_text())
    x = np.asarray(doc["periods"])
    if x.shape != (131,) or not np.allclose(x, np.arange(131)/10, rtol=0, atol=1e-14):
        raise ValueError("Unexpected MPS grid")
    ref = doc["runs"]["typical_converged"]
    rows = {}
    paths = dict(archive=archived, replay=HERE / "replay" / archived.name,
                 fine=DATA / "mps" / f"n{n}_96_2.json")
    for key, p in paths.items():
        d = json.loads(p.read_text())
        validate(d, n, 96 if key == "fine" else 64, source, ref, x)
        rows[key] = d
    z = np.asarray(rows["fine"]["sz"])
    delta = z - ref["sz"]
    se = np.asarray(ref["se"])
    if not (np.isfinite(se).all() and np.all(se[1:] > 0)):
        raise ValueError("Invalid standard errors")
    gap = metrics(x, z - rows["archive"]["sz"])
    same_host = metrics(x, z - rows["replay"]["sz"])
    return dict(N=n, cutoffs=ref["cutoffs"], R=ref["R"], x=x.tolist(),
                input_sha256={p.relative_to(ROOT).as_posix():digest(p)
                              for p in [source, *paths.values()]},
                cap_96_minus_64=gap, cap_96_minus_replay_64=same_host,
                replay_64_minus_archive=metrics(x, np.subtract(rows["replay"]["sz"], rows["archive"]["sz"])),
                cap_96_minus_typical=metrics(x, delta),
                typical_rms_se=float(np.mean(se**2)**0.5),
                mean_squared_pointwise_ratio=float(np.mean((delta[1:]/se[1:])**2)),
                within_cap_tolerance=max(gap["max_abs"], same_host["max_abs"]) <= 0.001,
                investigation_threshold=max(0.003, gap["max_abs"]),
                seconds_96=rows["fine"]["seconds"], seconds_replay_64=rows["replay"]["seconds"],
                max_norm2_drift=rows["fine"]["max_norm2_drift"])


def render(result, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, gray = "#172D40", "#496473"
    teal, violet = "#00796C", "#6548A1"
    fig, grid = plt.subplots(3, 2, figsize=(12.7, 8.6), sharex=True, sharey="row")
    fig.subplots_adjust(left=.09, right=.973, top=.827, bottom=.144, hspace=.26, wspace=.10)
    fig.text(.087,.931,"Purified MPS   /   Reference sensitivity",fontsize=17,color=ink,weight="bold")
    for r, axes in zip(result, grid.T, strict=True):
        n = r["N"]
        x = r["x"]
        base = json.loads((DATA / f"n{n}.json").read_text())["runs"]["typical_converged"]
        se = np.asarray(base["se"])
        z = np.asarray(base["sz"]) + r["cap_96_minus_typical"]["signed"]
        a,b,c = axes
        a.set_title(f"{n} ions   /   {r['R']} random-phase samples",weight="bold",fontsize=11,color=ink,pad=10)
        a.plot(x,z,color=teal,lw=1.6,label="MPS cap 96")
        a.plot(x,base["sz"],"o",markevery=2,ms=3,mfc="white",mec=violet,label="Random phase")
        for bound in [-1,1]:
            b.axhline(bound,color=gray,lw=1,ls="--")
        b.plot(x,1e3*np.array(r["cap_96_minus_64"]["signed"]),color=teal,lw=1.5)
        c.fill_between(x,-se,se,facecolor="#DFD9F0",label="±1 pointwise SE")
        c.plot(x,r["cap_96_minus_typical"]["signed"],color=violet,lw=1.4)
        for ax in axes:
            ax.set_xlim(0,13)
            ax.set_xticks([0,2,4,6,8,10,12,13])
            ax.spines[["right","top"]].set_visible(False)
            ax.spines[["left","bottom"]].set_color("#BDCED5")
            ax.tick_params(colors=gray,labelsize=9.5)
            ax.grid(axis="y",lw=.6,color="#e1e9ed")
            ax.set_axisbelow(True)
        c.set_xlabel("Bare Rabi periods",color=gray)
    for ax, label in zip(grid[:,0],["Spin expectation","(Cap 96 − cap 64) × 10³","Cap 96 − random phase"]):
        ax.set_ylabel(label,color=ink,weight="bold",fontsize=10)
    fig.legend(handles=[*grid[0,0].get_lines(),grid[2,0].collections[0]],frameon=False,
               loc="upper right",bbox_to_anchor=(.98,.975),ncol=3,fontsize=10)
    fig.text(.087,.046,"Dashed lines mark ±0.001. The shaded band gives the sampling error at each time. Adjacent errors are correlated.",
             fontsize=10,color=gray)
    fig.savefig(path,dpi=154,metadata={"Software":None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plot", type=Path)
    opt = p.parse_args()
    result = [compare(n) for n in (4,5)]
    if opt.plot:
        render(result, opt.plot)
    print(json.dumps(result, indent=1, allow_nan=False))
