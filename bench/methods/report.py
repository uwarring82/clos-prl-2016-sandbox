# SPDX-License-Identifier: MIT
"""Summarise bench/methods/results/*.json into a figure and a Markdown table.

python -I bench/methods/report.py   # writes results/summary.md and results/methods.png
"""
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
INK, MUTED, GRID = "#1a1a1a", "#6b6b6b", "#e3e3e3"
BLUE, ORANGE = "#257de0", "#f47230"


def load(name):
    p = RES / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else None


def rms(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


def main():
    lines = ["# Benchmark summary (generated)", ""]
    v = load("validate")
    if v:
        lines += ["## One to three ions against dense ED", "",
                  "| Ions | Cutoff | Dimension | Dense ED (s) | Chebyshev, exact ensemble: max error / time (s) | Typicality R = 4 / 16 / 64: RMS error |",
                  "|---:|---:|---:|---:|---|---|"]
        for r in v["rows"]:
            t = " / ".join(f"{x['rms_err']:.3f}" for x in r["typical"])
            lines.append(f"| {r['N']} | {r['nc']} | {r['dim']} | {r['dense_s']:.2f} | "
                         f"{r['exact']['max_err']:.1e} / {r['exact']['s']:.1f} | {t} |")
        lines.append("")
    for N in (4, 5):
        d = load(f"n{N}")
        if not d:
            continue
        runs = d["runs"]
        ref_key = "typical_converged"
        lines += [f"## {N} ions", "", "| Run | Cutoffs | Dimension | Retained weight | Wall time (s) | RMS vs converged | Max vs converged |",
                  "|---|---|---:|---:|---:|---:|---:|"]
        ref = runs.get(ref_key)
        for k, r in runs.items():
            cut = r.get("cutoffs", [r.get("nc")] * N)
            err = (f"{rms(r['sz'], ref['sz']):.4f} | {np.abs(np.subtract(r['sz'], ref['sz'])).max():.4f}"
                   if ref and k != ref_key else "– | –")
            lines.append(f"| {k} | {cut} | {r.get('dim', '–')} | {r.get('retained', float('nan')):.4f} | {r['s']:.0f} | {err} |")
        if ref:
            lines.append(f"\nConverged run: mean standard error {np.mean(ref['se']):.4f}, R = {ref['R']}.")
        lines.append("")
    s = load("schmidt")
    if s:
        lines += ["## Schmidt ranks of propagated pure components (discarded weight 1e-4)", "",
                  "| Ions | Start | Periods | Bond dimension per cut (spin | m1 | ...) | Largest entropy (bits) |",
                  "|---:|---|---:|---|---:|"]
        for r in s["results"]:
            chis = [b["chi"]["0.0001"] for b in r["bonds"]]
            lines.append(f"| {r['N']} | {r['start']} | {r['periods']} | {chis} | {max(b['entropy_bits'] for b in r['bonds']):.2f} |")
        lines.append("")
    (RES / "summary.md").write_text("\n".join(lines) + "\n")
    figure(v)
    print((RES / "summary.md").read_text())


def figure(v):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0), gridspec_kw=dict(width_ratios=[1, 1.25, 1.25]))
    ax = axes[0]
    if v:
        dims = np.array([r["dim"] for r in v["dense_eigh"]]); ts = np.array([r["s"] for r in v["dense_eigh"]])
        k = np.polyfit(np.log(dims), np.log(ts), 1)
        xs = np.logspace(3, np.log10(2 ** 15) + 0.2, 50)
        ax.loglog(dims, ts, "o", color=MUTED, ms=5)
        ax.loglog(xs, np.exp(np.polyval(k, np.log(xs))), color=MUTED, lw=1.5, ls="--")
        ax.axvline(2 ** 15, color=GRID, lw=6, zorder=0)
        ax.set_xlim(7e2, 1.5e6)
        ax.text(2 ** 15 * 1.12, 0.35, "2¹⁵: memory limit\nquoted in 2016", va="bottom", ha="left", color=MUTED, fontsize=8)
        pts = []
        for N in (4, 5):
            d = load(f"n{N}")
            if d and "typical_converged" in d["runs"]:
                r = d["runs"]["typical_converged"]
                pts.append((r["dim"], r["s"], f"{N} ions"))
        for dim, s, lab in pts:
            ax.loglog(dim, s, "o", color=BLUE, ms=7)
            ax.annotate(lab, (dim, s), textcoords="offset points", xytext=(6, -12), color=INK, fontsize=8)
        ax.set_xlabel("Hilbert-space dimension")
        ax.set_ylabel("Wall time (s), two cores")
        ax.set_title(f"Dense diagonalisation grows as D^{k[0]:.1f};\nmatrix-free runs pass 2¹⁵ (blue)", fontsize=10, color=INK, loc="left")
        ax.grid(True, which="major", color=GRID, lw=0.6)
    for ax, N in zip(axes[1:], (4, 5)):
        d = load(f"n{N}")
        if not d:
            ax.set_visible(False)
            continue
        p = np.array(d["periods"]); runs = d["runs"]
        a = runs["dense_paper_cutoff"]
        ax.plot(p, a["sz"], color=ORANGE, lw=1.6, label=f"dense ED, levels 0–{a['nc']} per mode")
        if "typical_converged" in runs:
            c = runs["typical_converged"]
            z, se = np.array(c["sz"]), np.array(c["se"])
            ax.fill_between(p, z - 2 * se, z + 2 * se, color=BLUE, alpha=0.18, lw=0)
            ax.plot(p, z, color=BLUE, lw=2, label=f"converged, typicality R={c['R']} (±2 s.e.)")
        ax.axhline(0, color=GRID, lw=1)
        ax.set_xlim(0, 13)
        ax.set_xlabel("Time (bare Rabi periods)")
        ax.set_ylabel("⟨σz⟩")
        if "typical_converged" in runs:
            gap = np.abs(np.subtract(a["sz"], runs["typical_converged"]["sz"])).max()
            ax.set_title(f"{N} ions: levels 0–{a['nc']} per mode miss the converged\ntrace by at most {gap:.3f} (Table III values)", fontsize=10, color=INK, loc="left")
        ax.legend(frameon=False, fontsize=8, loc="upper right")
        ax.set_ylim(-0.8, 1.15)
        ax.grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(RES / "methods.png", dpi=150)


if __name__ == "__main__":
    main()
