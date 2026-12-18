# SPDX-License-Identifier: MIT
# Provenance: written with AI assistance (Claude Sonnet 5.5) in December 2026 for the Clos et al. 2016 reproduction; builds on clos_ed.py and chain.py.
"""python stats_clos.py params.json -> Fig. 3 window statistics (mean mu, fluctuation delta of sigma_z) per omega_z, compared with a 2015 table.

Params (JSON; reference paths are absolute or relative to the JSON):
  N, nc, w1 (MHz), Om (MHz), eta1, nbar (number or list of N), window_tau [a, b] and npts (times a/Om..b/Om us, linspace),
  modes: "chain" (frequency ratios and amplitudes b_j from chain.modes) or {"ratios": [...], "weights": [...] | null},
  reference: table whose columns 0..2 are omega_z, mu, delta (MHz, as in the 2015 files); method "dense" (default) | "mf"; outdir.
Output (outdir): stats.csv, stats.json (parameters, parameter_sha256, per-omega_z rows, rms_mu, rms_delta, max abs differences), stats.png.
"""
import argparse, hashlib, json, sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from chain import modes as chain_modes
from clos_ed import evolve


def run(p, base):
    N, nc, Om = p["N"], p["nc"], p["Om"]
    spec = p.get("modes", "chain")
    if spec == "chain":
        ratios, weights = chain_modes(N, 0)
    else:
        ratios = np.asarray(spec["ratios"], float)
        weights = None if spec.get("weights") is None else np.asarray(spec["weights"], float)
    w = p["w1"] * np.asarray(ratios, float)
    a, b = p["window_tau"]
    times = np.linspace(a / Om, b / Om, p["npts"])
    ref = np.loadtxt(base / p["reference"], ndmin=2)[:, :3]
    method = p.get("method", "dense")
    rows = []
    for wz, mu_ref, de_ref in ref:
        if method == "dense":
            sz, _ = evolve(N, nc, w, p["eta1"], Om, float(wz), p["nbar"], times, weights=weights)
        else:
            from clos_mf import evolve_mf
            sz, _, _ = evolve_mf(N, nc, w, p["eta1"], Om, float(wz), p["nbar"], times, weights=weights,
                                 exact=p.get("exact", True), return_stderr=True)
        rows.append((wz, mu_ref, float(sz.mean()), de_ref, float(sz.std(ddof=1))))
    r = np.array(rows)
    d_mu, d_de = r[:, 2] - r[:, 1], r[:, 4] - r[:, 3]
    return r, dict(rms_mu=float(np.sqrt(np.mean(d_mu**2))), rms_delta=float(np.sqrt(np.mean(d_de**2))),
                   max_mu=float(abs(d_mu).max()), max_delta=float(abs(d_de).max()), n_points=len(r),
                   mode_ratios=list(map(float, ratios)), mode_weights=None if weights is None else list(map(float, weights)))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("params", type=Path)
    args = ap.parse_args()
    raw = args.params.read_bytes()
    p = json.loads(raw)
    base = args.params.resolve().parent
    r, summary = run(p, base)
    out = base / p.get("outdir", ".")
    out.mkdir(parents=True, exist_ok=True)
    np.savetxt(out / "stats.csv", r, delimiter=",", comments="", header="wz_MHz,mu_ref,mu_new,delta_ref,delta_new", fmt="%.6g")
    (out / "stats.json").write_text(json.dumps(dict(parameters=p, parameter_sha256=hashlib.sha256(raw).hexdigest(),
                                                    summary=summary, rows=r.tolist()), indent=2, allow_nan=False) + "\n")
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.5))
    for ax, i, name in ((axs[0], 1, "mu"), (axs[1], 3, "delta")):
        ax.plot(r[:, 0], r[:, i], "k.", label="2015 numerics"); ax.plot(r[:, 0], r[:, i + 1], "r-", label="new ED")
        ax.set(xlabel="omega_z/2pi (MHz)", ylabel=name); ax.legend()
    fig.tight_layout(); fig.savefig(out / "stats.png", dpi=160)
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
