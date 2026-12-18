#!/usr/bin/env python3
"""Compare spin–Fock participation and trajectory spectra at two cutoffs."""

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import platform
import subprocess
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import eigh, svdvals
from scipy.special import xlogy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "numerics"))

import chain
import clos_ed


def git_commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT, stderr=subprocess.DEVNULL, text=True,
        ).strip() or "nogit"
    except (OSError, subprocess.CalledProcessError):
        return "nogit"


def compute(N, nc, w, b, times, params):
    H = clos_ed.hamiltonian(
        N, nc, w, params["eta1"], params["Om"], params["wz"], weights=b
    )
    p, retained = clos_ed._thermal_weights(N, nc, params["nbar"])
    keep = p > params["p_min"]
    D = H.shape[0]
    energies, vectors = eigh(H)
    phases = np.exp(-2j * np.pi * energies[:, None] * times[None, :])

    pr_avg = np.zeros(times.size)
    s_avg = np.zeros(min(D, times.size))
    rank_avg = 0.0
    for k in np.flatnonzero(keep):
        # k indexes the spin-up block. Changing from the energy basis to
        # the spin–Fock basis preserves singular values, but not PR.
        trajectory_e = vectors[k, :].conj()[:, None] * phases
        probabilities = np.abs(vectors @ trajectory_e) ** 2
        pr = 1.0 / np.sum(probabilities**2, axis=0)
        s = svdvals(trajectory_e)
        s /= np.linalg.norm(s)
        q = s**2
        rank = np.exp(-np.sum(xlogy(q, q)))

        # Do not renormalize the mixture after dropping low-weight states.
        pr_avg += p[k] * pr
        s_avg += p[k] * s
        rank_avg += p[k] * rank

    return {
        "nc": nc,
        "dimension": D,
        "thermal_fock_probability_retained": float(retained),
        "omitted_probability": float(p[~keep].sum()),
        "initial_states_used": int(keep.sum()),
        "haar_pr": (D + 1) / 2,
        "thermal_pr": pr_avg.tolist(),
        "max_thermal_pr": float(pr_avg.max()),
        "singular_value_index": list(range(1, s_avg.size + 1)),
        "thermal_normalized_singular_values": s_avg.tolist(),
        "thermal_effective_rank": float(rank_avg),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, choices=(1, 2), required=True)
    parser.add_argument("--nc", type=int, default=10)
    parser.add_argument("--out-dir", type=Path, default=Path("."))
    args = parser.parse_args()
    if args.nc < 1:
        parser.error("--nc must be at least 1")

    cutoffs = [args.nc, args.nc // 2]
    params = {
        "N": args.N, "nc": args.nc, "cutoffs": cutoffs, "center": 0,
        "w1": 0.724, "eta1": 0.54, "Om": 0.73, "wz": 0.0, "nbar": 0.8,
        "p_min": 1e-4, "n_times": 201,
    }
    params["t_max_us"] = 14.7 / params["Om"]
    times = np.linspace(0, params["t_max_us"], params["n_times"])
    w_ratio, b = chain.modes(args.N, center=params["center"])
    w = params["w1"] * w_ratio
    params.update(w_ratio=w_ratio.tolist(), w=w.tolist(), weights=b.tolist())

    runs = [compute(args.N, nc, w, b, times, params) for nc in cutoffs]
    fig, (ax_pr, ax_s) = plt.subplots(1, 2, figsize=(11, 4.2))
    for run in runs:
        label = f"$n_c={run['nc']}$"
        line, = ax_pr.plot(times, run["thermal_pr"], label=label)
        color = line.get_color()
        ax_pr.axhline(
            run["haar_pr"], color=color, linestyle="--", label=f"Haar, {label}"
        )
        ax_s.semilogy(
            run["singular_value_index"], run["thermal_normalized_singular_values"],
            color=color, label=label, nonpositive="mask",
        )
        print(
            f"N={args.N} nc={run['nc']} D={run['dimension']}: "
            f"max thermal PR={run['max_thermal_pr']:.8g} "
            f"(Haar={run['haar_pr']:.8g}), "
            f"thermal effective rank={run['thermal_effective_rank']:.8g}, "
            f"omitted probability={run['omitted_probability']:.8g}"
        )

    ax_pr.set(xlabel=r"Time ($\mu$s)", ylabel="Thermal participation ratio")
    ax_s.set(xlabel="Singular-value index", ylabel="Thermal mean normalized singular value")
    ax_pr.legend()
    ax_s.legend()
    fig.tight_layout()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    stem = args.out_dir / f"a2_participation_N{args.N}_nc{args.nc}"
    fig.savefig(stem.with_suffix(".png"), dpi=180)
    plt.close(fig)
    data = {
        "provenance": {
            "utc_timestamp": datetime.now(timezone.utc).isoformat(),
            "git_commit": git_commit(),
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "parameters": params,
        },
        "times_us": times.tolist(),
        "runs": runs,
    }
    stem.with_suffix(".json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
