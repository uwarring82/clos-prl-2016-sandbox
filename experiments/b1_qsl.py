#!/usr/bin/env python3
"""Compute pure-state speed limits and their truncated thermal averages."""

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
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "numerics"))
from chain import modes
from clos_ed import _thermal_weights, hamiltonian


def git_commit():
    try:
        return subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
            stderr=subprocess.DEVNULL, text=True, timeout=5,
        ).strip() or "nogit"
    except (OSError, subprocess.SubprocessError):
        return "nogit"


def first_below(t, y, level=0.05):
    hits = np.flatnonzero(y < level)
    return float(t[hits[0]]) if hits.size else np.nan


def first_zero(t, y):
    hits = np.flatnonzero((y[1:] == 0) | (y[:-1] * y[1:] < 0))
    if y[0] == 0:
        return float(t[0])
    if not hits.size:
        return np.nan
    i = hits[0]
    return float(t[i] - y[i] * (t[i + 1] - t[i]) / (y[i + 1] - y[i]))


def json_ready(x):
    if isinstance(x, np.ndarray):
        return json_ready(x.tolist())
    if isinstance(x, dict):
        return {k: json_ready(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [json_ready(v) for v in x]
    if isinstance(x, (float, np.floating)) and not np.isfinite(x):
        return None
    return x


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--N", type=int, choices=(1, 2), required=True)
    parser.add_argument("--nc", type=int, default=10)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    if args.nc < 0:
        parser.error("--nc must be nonnegative")

    N, nc = args.N, args.nc
    w1, eta1, Om, wz, nbar, p_cut = 0.724, 0.54, 0.73, 0.0, 0.8, 1e-4
    t = np.linspace(0, 14.7 / Om, 201)
    w_ratio, b = modes(N, center=0)
    w = w1 * w_ratio
    p, retained = _thermal_weights(N, nc, nbar)
    ks = np.flatnonzero(p > p_cut)
    omitted = float(p[p <= p_cut].sum())

    # Diagonalize in angular units (rad/us); the eigenvectors are unchanged.
    E, V = eigh(2 * np.pi * hamiltonian(N, nc, w, eta1, Om, wz, weights=b))
    phase = np.exp(-1j * E[:, None] * t)
    V_down = np.ascontiguousarray(V[p.size:])
    fields = ("DeltaE", "E_mean_minus_ground", "t_MT", "t_ML", "t_actual", "t_sz0")
    rows = []
    thermal_S, thermal_sz = np.zeros_like(t), np.zeros_like(t)
    print(f"Omitted probability: {omitted:.8g} (within Fock cutoff)")
    print(f"{'k':>8} {'p_k':>11} {'DeltaE':>11} {'t_MT':>11} {'t_ML':>11}"
          f" {'t_actual':>11} {'t_sz0':>11}")
    for k in ks:
        q = np.abs(V[k]) ** 2
        gap = float(q @ (E - E[0]))
        delta = float(np.sqrt(q @ ((E - E[0]) - gap) ** 2))
        mt = np.pi / (2 * delta) if delta > 0 else np.inf
        ml = np.pi / (2 * gap) if gap > 0 else np.inf
        S = np.abs(q @ phase) ** 2
        down = V_down @ (V[k].conj()[:, None] * phase)
        sz = 1 - 2 * np.sum(np.abs(down) ** 2, axis=0)
        actual, sz0 = first_below(t, S), first_zero(t, sz)
        thermal_S += p[k] * S
        thermal_sz += p[k] * sz
        rows.append(dict(k=int(k), p_k=float(p[k]), S=S, sigma_z=sz,
                         **dict(zip(fields, (delta, gap, mt, ml, actual, sz0)))))
        print(f"{k:8d} {p[k]:11.6g} {delta:11.6g} {mt:11.6g} {ml:11.6g}"
              f" {actual:11.6g} {sz0:11.6g}")

    # Use original probabilities; unresolved pure-state times propagate as NaN.
    means = {f: sum(r["p_k"] * r[f] for r in rows) for f in fields}
    used = float(p[ks].sum())
    sz0 = first_zero(t, thermal_sz)
    print(f"{'p-mean':>8} {used:11.6g}" +
          "".join(f" {means[f]:11.6g}" for f in fields if f != "E_mean_minus_ground"))
    print(f"Thermal trace zero-crossing: {sz0:.6g} us")

    top = sorted(rows, key=lambda r: -r["p_k"])[:3]
    fig, (ax_s, ax_z) = plt.subplots(2, 1, figsize=(8, 7), layout="constrained")
    for i, r in enumerate(top):
        line, = ax_s.plot(t, r["S"], label=f"k={r['k']}")
        for key, style in (("t_MT", "--"), ("t_ML", ":")):
            if np.isfinite(r[key]):
                ax_s.axvline(r[key], color=line.get_color(), ls=style, alpha=0.7,
                             label=key if i == 0 else None)
    ax_s.axhline(0.05, color="0.65", lw=0.8)
    ax_s.set(ylabel="Survival probability", xlabel="Time (µs)", title=f"N={N}, nc={nc}")
    ax_s.legend()
    ax_z.plot(t, thermal_sz)
    ax_z.axhline(0, color="0.65", lw=0.8)
    if np.isfinite(sz0):
        ax_z.axvline(sz0, color="0.3", ls="--", label=f"First zero: {sz0:.3g} µs")
        ax_z.legend()
    ax_z.set(xlabel="Time (µs)", ylabel=r"Thermal $\langle\sigma_z\rangle$")

    provenance = dict(
        utc_timestamp=datetime.now(timezone.utc).isoformat(), git_commit=git_commit(),
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        parameters=dict(N=N, nc=nc, center=0, w1=w1, eta1=eta1, Om=Om, wz=wz,
                        nbar=nbar, p_cut=p_cut, w=w, weights=b, t_stop_us=t[-1],
                        n_times=t.size, survival_threshold=0.05),
    )
    data = dict(
        provenance=provenance, times_us=t, E_ground_rad_per_us=E[0],
        omitted_probability=omitted, included_probability=used,
        fock_retained_probability=float(retained), pure_states=rows,
        plotted_k=[r["k"] for r in top], thermal_means=means,
        thermal_trace=dict(S=thermal_S, sigma_z=thermal_sz, t_sz0=sz0,
                           t_actual=first_below(t, thermal_S)),
        notes="Thermal sums are not renormalized. Survival times use the first "
              "sample below threshold; zero-crossings are linearly interpolated. "
              "Nonfinite values are null. Energies are in rad/us and times in us.",
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out_dir / "b1_qsl.png", dpi=160)
    plt.close(fig)
    (args.out_dir / "b1_qsl.json").write_text(
        json.dumps(json_ready(data), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
