# SPDX-License-Identifier: MIT
"""Cost model for matrix-free typicality runs, calibrated on the 4- and 5-ion runs.

t = c * R * matvecs * dim * sum_j q_j, c from results/n4.json and n5.json;
matvecs ~ 2 pi * halfwidth * T + 20 per output step. Assumes end-ion, equal-mass
axial chains, eta = 0.54 single-ion scale, nbar = 1 in every mode, Om = 1.6 MHz,
13 bare periods sampled every 0.1 period. Modes with eta^2 (2 nbar + 1) < 0.02
become spectators on a 7-level window (S = R draws). Prints a Markdown table.
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "numerics"))
from chain import modes  # noqa: E402


def calibration():
    cs = []
    for N in (4, 5):
        r = json.loads((HERE / f"results/n{N}.json").read_text())["runs"]["typical_converged"]
        cs.append(r["s"] / (r["matvecs"] * r["R"] * r["dim"] * sum(np.array(r["cutoffs"]) + 1)))
    return float(np.mean(cs))


def estimate(N, c, R=16, nbar=1.0, Om=1.6, w1=0.709, active_q=12, window=7, threshold=0.02, spectators=True):
    ratios, b = modes(N)
    w = w1 * ratios
    eta = 0.54 * b * np.sqrt(w[0] / w)
    act = eta ** 2 * (2 * nbar + 1)
    spect = (act < threshold) if spectators else np.zeros(N, bool)
    q = np.where(spect, window, active_q)
    top = np.where(spect, 2 * nbar + window // 2, active_q - 1)  # typical highest level
    dim = 2 * int(np.prod(q.astype(float)))
    half = (w * top).sum() / 2 + Om / 2
    T = 13 / Om
    matvecs = 2 * np.pi * half * T + 20 * 130
    seconds = c * R * matvecs * dim * q.sum()
    mem_gib = 6 * dim * R * 16 / 2 ** 30
    return dict(N=N, spectators=int(spect.sum()), dim=dim, hours=seconds / 3600, mem_gib=mem_gib)


if __name__ == "__main__":
    c = calibration()
    print(f"calibrated c = {c * 1e9:.3f} ns\n")
    print("| Ions | Spectator modes | Dimension | Time on 2 cores, R = 16 (h) | Memory (GiB) | Without spectators: dimension / time (h) |")
    print("|---:|---:|---:|---:|---:|---|")
    for N in range(3, 10):
        e, f = estimate(N, c), estimate(N, c, spectators=False)
        print(f"| {N} | {e['spectators']} | {e['dim']:.2e} | {e['hours']:.2g} | {e['mem_gib']:.2g} | {f['dim']:.2e} / {f['hours']:.2g} |")
