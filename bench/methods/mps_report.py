# SPDX-License-Identifier: MIT
"""Verify the stored comparisons and plot the full-grid and control residuals."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
ROOT = RES / "mps"


def read(path):
    return json.loads(path.read_text())


def gap(x):
    return float(np.mean(x*x)**.5), float(np.max(abs(x)))


def load(n):
    path = RES / f"n{n}.json"
    doc = read(path)
    t = np.array(doc["periods"])
    runs = {}
    for key in ("16_1", "24_1", "24_2", "32_1", "40_1", "32_1_small", "48_1_small"):
        r = read(ROOT / f"n{n}_{key}.json")
        if r["source_sha256"] != sha256(path.read_bytes()).hexdigest():
            raise ValueError(f"{path.name} has changed since this run")
        ref = doc["runs"][r["reference"]]
        z = np.asarray(r["sz"])
        if z.shape != t.shape or not np.isfinite(z).all():
            raise ValueError("Invalid trace")
        np.testing.assert_allclose(gap(z-ref["sz"]), [r["rms_gap"], r["max_gap"]], atol=1e-14)
        np.testing.assert_allclose(np.max(abs(np.array(r["norm2"])-1)), r["max_norm2_drift"])
        runs[key] = z
        print(n, key, "RMS, peak, max norm² drift", r["rms_gap"], r["max_gap"], r["max_norm2_drift"])
    for a, b in (("16_1", "24_1"), ("24_1", "32_1"), ("32_1", "40_1"), ("24_1", "24_2")):
        print(n, a, "vs", b, "RMS, peak", *gap(runs[a]-runs[b]))
    return t, doc["runs"], runs


def plot(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ink, teal, amber, blue = "#152e42", "#007869", "#c4531b", "#385498"
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":10, "text.color":ink,
                         "axes.labelcolor":ink, "axes.edgecolor":"#b3c2c8",
                         "axes.spines.top":False, "axes.spines.right":False,
                         "xtick.color":ink, "ytick.color":ink, "legend.frameon":False})
    fig = plt.figure(figsize=(12, 8.3))
    gs = fig.add_gridspec(3, 2, height_ratios=(1.35, 1, 1.12), hspace=.66, wspace=.2,
                          left=.08, right=.97, bottom=.08, top=.86)
    fig.text(.08, .95, "Thermal spin dynamics at zero detuning", size=19, weight="bold")
    fig.text(.08, .909, "Clos et al. (2016)   /   Fig. 2(a) settings   /   Equal masses, end ion   /   131 simulation points", size=11)
    for col, n in enumerate((4, 5)):
        t, data, runs = load(n)
        ref = data["typical_converged"]
        z, se = np.asarray(ref["sz"]), np.asarray(ref["se"])
        v = runs["40_1"]
        ax = fig.add_subplot(gs[0, col])
        ax.set_title(f"{n} ions   ·   {ref['dim']:,} dimensions", loc="left", weight="bold", color=ink, pad=10)
        ax.fill_between(t, z-2*se, z+2*se, color=blue, alpha=.19, lw=0)
        ax.plot(t, z, color=blue, lw=1.2, label=f"PR #20, R = {ref['R']} (±2 SE)")
        ax.plot(t, v, color=teal, lw=1.45, ls="--", label="Purified MPS, χ = 40")
        ax.set_ylim(-.86, 1.1)
        ax.legend(loc="upper right", fontsize=9)
        if not col:
            ax.set_ylabel("⟨σz⟩")
        ax = fig.add_subplot(gs[1, col])
        ax.set_title("Residuals on the same grid", loc="left", weight="bold", color=ink, pad=9)
        ax.plot(t, v-z, color=blue, lw=1.2, label="MPS − PR #20")
        ax.plot(t, v-runs["32_1"], color=amber, lw=1.35, label="χ = 40 − χ = 32")
        ax.set_ylim(-.052, .06)
        ax.legend(loc="upper left", ncol=2, fontsize=9)
        if not col:
            ax.set_ylabel("Difference in ⟨σz⟩")
    ctrl = read(ROOT / "control.json")["post_hoc_n5_control"]
    d = z - data["hybrid_spectator_mode5"]["sz"]
    c = np.array(ctrl["control_trace"])
    np.testing.assert_allclose(np.corrcoef(c[1:], d[1:])[0, 1], ctrl["correlation"])
    ax = fig.add_subplot(gs[2, :])
    ax.set_title(f"Five-ion spectator check   ·   Full minus hybrid, r = {ctrl['correlation']:.4f} for t > 0",
                 loc="left", weight="bold", color=ink, pad=10)
    ax.plot(t, d, color=ink, lw=1.9, label="Saved difference")
    ax.plot(t, c, color=amber, ls="--", lw=1.5, label="Same phases, η₅ = 0, reduced cutoffs")
    ax.plot(t, d-c, color=teal, lw=1.2, label="Saved − control")
    ax.set_ylim(-.095, .116)
    ax.set_ylabel("Difference in ⟨σz⟩")
    ax.set_xlabel("Time in bare Rabi periods (all panels)")
    ax.legend(loc="upper left", ncol=3, fontsize=9)
    for ax in fig.axes:
        ax.grid(axis="y", color="#dce4e7", lw=.65)
        ax.set_axisbelow(True)
        ax.set_xlim(0, 13)
        ax.set_xticks(np.arange(14))
    fig.savefig(path, dpi=154)
    plt.close(fig)


if __name__ == "__main__":
    import sys
    plot(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "comparison.png")
