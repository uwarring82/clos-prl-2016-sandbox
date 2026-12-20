# SPDX-License-Identifier: MIT
"""Independent replay of two changed preparations with the pinned complex solver.

Explicit unitary stepping replaces the spectral gap sum. Simpson integration
over lags replaces the sinc kernel. An ungrouped pair sum replaces the grouped
infinite-time SD. Reads the archived records only for comparison.
"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import eigh, expm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "numerics"), str(ROOT / "bench/methods"), str(HERE)]
from chain import modes
from clos_ed import hamiltonian
from forecast import ARMS, OUT
from propagators import TABLE3

CASES = (("half2", 3), ("double2", 7))
NC, RATE = 22, 40


def replay(arm, j):
    n, means = ARMS[arm]
    axial, drive, _ = TABLE3[n]
    ratio, b = modes(n)
    det = (53 + 100*j) / 1000
    h = hamiltonian(n, NC, axial * ratio, 0.54, drive, det, weights=b)
    m = len(h) // 2
    k = np.arange(NC + 1)
    w = np.ones(1)
    for mean in means:
        w = np.kron(w, (mean / (1 + mean))**k / (1 + mean))
    step = expm(-2j * np.pi * h / (RATE * drive))
    psi = np.eye(2*m, m, dtype=complex)
    z, overlap = [], []
    for _ in range(13*RATE + 1):
        p = np.abs(psi)**2
        z.append(float((p[:m].sum(0) - p[m:].sum(0)) @ w))
        overlap.append(float(w @ p[:m] @ w))
        psi = step @ psi
    z = np.array(z[RATE:])
    lag = np.arange(12*RATE + 1) / RATE
    q12 = 2 * simpson((12 - lag) * np.array(overlap[:12*RATE + 1]), x=lag) / 144
    energy, v = eigh(h)
    up = v[:m]
    rho = up.conj().T @ (w[:, None] * up)
    sz = 2 * up.conj().T @ up - np.eye(2*m)
    pair = np.abs(rho * sz.T)**2
    sd_inf = float(np.sqrt(pair.sum() - pair.trace()))
    q_inf = float((np.abs(rho.diagonal())**2).sum())
    rec = json.loads((OUT / "runs" / f"t{n}_{j}.json").read_bytes())["arms"][arm]["high"]
    feat = json.loads((OUT / "runs" / f"f{n}_{j}.json").read_bytes())["arms"][arm]
    return dict(arm=arm, kHz=round(1000*det), norm_drift=float(abs(np.linalg.norm(psi, axis=0)**2 - 1).max()),
                trace_max_abs=float(np.abs(z - np.array(rec["trace"])).max()),
                sd12_rel=float(z[::2].std(ddof=1) / rec["12"]["sd"] - 1),
                sd12_40_rel=float(z.std(ddof=1) / rec["12"]["sd40"] - 1),
                q12_rel=float(q12 / feat["12"] - 1), q_inf_rel=q_inf / feat["inf"] - 1,
                sd_inf_rel=sd_inf / rec["inf"]["sd"] - 1)


if __name__ == "__main__":
    out = [replay(*case) for case in CASES]
    limits = dict(norm_drift=1e-10, trace_max_abs=1e-9, sd12_rel=1e-9, sd12_40_rel=1e-9,
                  q12_rel=1e-6, q_inf_rel=1e-9, sd_inf_rel=1e-9)
    for r in out:
        for key, limit in limits.items():
            if abs(r[key]) > limit:
                raise SystemExit(f"{r['arm']} {key} {r[key]:.3e} exceeds {limit:g}")
    print(json.dumps(dict(limits=limits, cases=out), indent=1, allow_nan=False))
