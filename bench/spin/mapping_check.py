# SPDX-License-Identifier: MIT
"""Check the exact map from the Clos et al. model to a spin–boson form.

Lab frame (numerics/clos_ed.py), ordinary MHz:
    H/h = sum_j w_j n_j + wz/2 sz + Om/2 (s+ D + s- D^dag),  D = prod_j exp(i eta_j x_j).
With V = |up><up| + |dn><dn| (x) D, V (s+ D) V^dag = s+, the up branch keeps its bath
untouched and the down branch sees the displaced oscillators:
    H''/h = Om/2 sx + wz/2 sz + sum_j w_j n_j
            + |dn><dn| (x) sum_j [ -w_j eta_j i(a_j^dag - a_j) + w_j eta_j^2 ].
For D = exp(+i eta x), the direct transform uses sign=-1 in mapped().
The sign=+1 control applies bath parity. Both keep the bias on the down branch.
The initial state |up> (x) rho_thermal is unchanged by V, so the bath starts in its own
thermal state and couples linearly through the projector S = |dn><dn|. <sz>(t) is the
same in both frames. Influence-functional methods then need only the correlation function
    C(t) = sum_j (w_j eta_j)^2 [ (2 nbar_j + 1) cos(2 pi w_j t) - i sin(2 pi w_j t) ]
and the static bias sum_j w_j eta_j^2 on |dn>.

python -I bench/spin/mapping_check.py > bench/spin/results/mapping_check.json
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "numerics"))
from clos_ed import evolve  # noqa: E402
from chain import modes  # noqa: E402

TABLE3 = {1: (0.724, 0.73, [0.8]), 2: (0.707, 0.95, [0.3, 1.0])}


def mapped(omega, eta, Om, nbar, nc, times, wz=0.0, sign=1):
    q = nc + 1
    a = np.diag(np.sqrt(np.arange(1, q)), 1)
    n, X, I = a.T @ a, 1j * (a.T - a), np.eye(q)

    def embed(op, j):
        out = np.ones((1, 1))
        for k in range(len(omega)):
            out = np.kron(out, op if k == j else I)
        return out
    d = q ** len(omega)
    Hb = sum(w * embed(n, j) for j, w in enumerate(omega))
    Hd = Hb + sum(sign * w * e * embed(X, j) for j, (w, e) in enumerate(zip(omega, eta)))
    Hd = Hd + sum(w * e * e for w, e in zip(omega, eta)) * np.eye(d)
    H = np.block([[Hb + wz / 2 * np.eye(d), Om / 2 * np.eye(d)], [Om / 2 * np.eye(d), Hd - wz / 2 * np.eye(d)]])
    p = np.ones(1)
    for nb in nbar:
        g = (nb / (1 + nb)) ** np.arange(q)
        p = np.kron(p, g / g.sum())
    E, V = eigh(H)
    c = V.conj().T[:, :d] * np.sqrt(p)[None, :]
    out = []
    for t in times:
        S = V @ (np.exp(-2j * np.pi * E * t)[:, None] * c)
        out.append(2 * float((abs(S[:d]) ** 2).sum()) - 1)
    return np.array(out)


def main():
    rows = []
    for N, nc, wz in ((1, 60, 0.0), (1, 60, 0.5), (1, 60, -0.5), (2, 22, 0.0)):
        w1, Om, nb = TABLE3[N]
        ratios, b = modes(N)
        omega = w1 * ratios
        eta = 0.54 * b * np.sqrt(omega[0] / omega)
        times = np.linspace(0, 13 / Om, 131)
        lab, _ = evolve(N, nc, omega, 0.54, Om, wz, nb, times, weights=b)
        for sign in (1, -1):
            z = mapped(omega, eta, Om, nb, nc, times, wz=wz, sign=sign)
            rows.append(dict(N=N, cutoff=nc, detuning_MHz=wz, sign=sign,
                             max_abs_difference=float(abs(z - lab).max())))
    print(json.dumps(dict(description="max |<sz>_mapped - <sz>_lab| over 131 samples, 0-13 bare periods",
                          rows=rows), indent=1))


if __name__ == "__main__":
    main()
