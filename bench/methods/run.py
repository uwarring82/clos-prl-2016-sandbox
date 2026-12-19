# SPDX-License-Identifier: MIT
"""Benchmarks of matrix-free propagators against dense ED, and 4–5 ion runs.

python -I bench/methods/run.py validate   # 1–3 ions vs dense ED, dense scaling
python -I bench/methods/run.py n4         # 4 ions: paper cutoff vs converged
python -I bench/methods/run.py n5         # 5 ions: paper cutoff vs converged
python -I bench/methods/run.py hybrid4    # spectator sampling, 4 ions
python -I bench/methods/run.py schmidt    # tensor-network proxy

Each writes bench/methods/results/<name>.json with timings and the host.
Use OPENBLAS_NUM_THREADS=2 on a two-core machine.
"""
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "numerics"))
from propagators import (TABLE3, SpinModes, chain_parameters, evolve_exact,  # noqa: E402
                         evolve_spectators, evolve_typical, thermal_weights)
from clos_ed import evolve as dense_evolve  # noqa: E402
from chain import modes  # noqa: E402

OUT = HERE / "results"
PERIODS = np.linspace(0, 13, 131)


def host():
    return dict(python=platform.python_version(), numpy=np.__version__,
                machine=platform.machine(), cpus=os.cpu_count(),
                blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"))


def save(name, data):
    OUT.mkdir(exist_ok=True)
    data["host"] = host()
    (OUT / f"{name}.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print("wrote", name, flush=True)


def dense(N, nc, times):
    w1, Om, nb = TABLE3[N]
    P = chain_parameters(N, w1, Om, nb)
    _, b = modes(N)
    t0 = time.perf_counter()
    z, retained = dense_evolve(N, nc, P["omega"], 0.54, Om, 0.0, nb, times, weights=b)
    return z, retained, time.perf_counter() - t0


def cutoffs(nbar, tail=1e-3, margin=2):
    out = []
    for n in nbar:
        q, k = n / (1 + n), 1
        while q ** k >= tail:
            k += 1
        out.append(k - 1 + margin)
    return out


def purity(nbar):
    return float(np.prod([1 / (2 * n + 1) for n in nbar]))


def validate():
    rows = []
    for N, nc in ((1, 20), (2, 10), (3, 6)):
        w1, Om, nb = TABLE3[N]
        P = chain_parameters(N, w1, Om, nb)
        times = PERIODS / Om
        ref, _, t_dense = dense(N, nc, times)
        m = SpinModes(P["omega"], P["eta"], Om, [nc] * N)
        t0 = time.perf_counter()
        z, _, ncomp = evolve_exact(m, nb, times, pcut=0)
        t_exact, mv = time.perf_counter() - t0, m.matvecs
        row = dict(N=N, nc=nc, dim=m.dim, purity=purity(nb), dense_s=t_dense,
                   exact=dict(max_err=float(abs(z - ref).max()), s=t_exact, components=ncomp, matvecs=mv),
                   typical=[])
        for R in (4, 16, 64):
            mt = SpinModes(P["omega"], P["eta"], Om, [nc] * N)
            t0 = time.perf_counter()
            zt, se = evolve_typical(mt, nb, times, R=R, seed=1)
            row["typical"].append(dict(R=R, rms_err=float(np.sqrt(np.mean((zt - ref) ** 2))),
                                       mean_se=float(se.mean()), s=time.perf_counter() - t0))
        rows.append(row)
        print(json.dumps(row), flush=True)
    # dense diagonalization cost (real symmetric, as in the i^n gauge)
    scaling = []
    rng = np.random.default_rng(0)
    for n in (1000, 2000, 3000, 4000, 5000, 6000):
        A = rng.standard_normal((n, n)); A = A + A.T
        t0 = time.perf_counter(); eigh(A, overwrite_a=True, check_finite=False)
        scaling.append(dict(dim=n, s=time.perf_counter() - t0))
        print(scaling[-1], flush=True)
    save("validate", dict(rows=rows, dense_eigh=scaling, periods=PERIODS.tolist()))


def run_n(N, paper_nc, typical_R, extra):
    w1, Om, nb = TABLE3[N]
    P = chain_parameters(N, w1, Om, nb)
    times = PERIODS / Om
    out = dict(N=N, parameters=dict(omega=P["omega"].tolist(), eta=P["eta"].tolist(), Om=Om, nbar=nb),
               periods=PERIODS.tolist(), runs={})
    z, retained, t = dense(N, paper_nc, times)
    out["runs"]["dense_paper_cutoff"] = dict(nc=paper_nc, retained=retained, s=t, dim=2 * (paper_nc + 1) ** N, sz=z.tolist())
    print(N, "dense", paper_nc, retained, round(t, 1), flush=True)
    for label, cuts, R in extra(nb):
        m = SpinModes(P["omega"], P["eta"], Om, cuts)
        t0 = time.perf_counter()
        zt, se = evolve_typical(m, nb, times, R=R, seed=7, grid=[30] * N)
        p = thermal_weights(nb, m.q, renormalise=False)
        out["runs"][label] = dict(cutoffs=cuts, dim=m.dim, retained=float(p.sum()), R=R, matvecs=m.matvecs,
                                  s=time.perf_counter() - t0, sz=zt.tolist(), se=se.tolist())
        print(N, label, cuts, m.dim, round(time.perf_counter() - t0, 1), flush=True)
        save(f"n{N}", out)
    return out, P, times


def n4():
    def extra(nb):
        c = cutoffs(nb)
        return [("typical_paper_cutoff", [6] * 4, 64), ("typical_converged", c, 64),
                ("typical_converged_plus2", [x + 2 for x in c], 64)]
    run_n(4, 6, 64, extra)


def n5():
    def extra(nb):
        c = cutoffs(nb)
        return [("typical_paper_cutoff", [4] * 5, 16), ("typical_converged", c, 16),
                ("typical_converged_minus2", [x - 2 for x in c], 16)]
    out, P, times = run_n(5, 4, 16, extra)
    c = cutoffs(P["nbar"])
    t0 = time.perf_counter()
    zs, ss = evolve_spectators(P, c[:4] + [0], [4], times, R=2, S=16, window=3, seed=3)
    out["runs"]["hybrid_spectator_mode5"] = dict(cutoffs=c[:4], window=3, R=2, S=16,
                                                 s=time.perf_counter() - t0, sz=zs.tolist(), se=ss.tolist())
    print(5, "hybrid", round(time.perf_counter() - t0, 1), flush=True)
    save("n5", out)


def hybrid4():
    """Spectator treatment of the weakest 4-ion mode (activity 0.013), against n4.json."""
    w1, Om, nb = TABLE3[4]
    P = chain_parameters(4, w1, Om, nb)
    times = PERIODS / Om
    c = cutoffs(nb)
    t0 = time.perf_counter()
    z, se = evolve_spectators(P, c[:3] + [0], [3], times, R=2, S=32, window=3, seed=11)
    save("n4_hybrid", dict(N=4, cutoffs=c[:3], spectator=4, window=3, R=2, S=32,
                           s=time.perf_counter() - t0, periods=PERIODS.tolist(), sz=z.tolist(), se=se.tolist()))


def schmidt():
    """Schmidt spectra of propagated pure Fock components across the chain cuts
    spin | m1 | m2 | ... (modes in frequency order): an MPS bond-dimension proxy."""
    res = []
    for N in (3, 4, 5):
        w1, Om, nb = TABLE3[N]
        P = chain_parameters(N, w1, Om, nb)
        cuts = cutoffs(nb)
        m = SpinModes(P["omega"], P["eta"], Om, cuts)
        typical_n = [int(round(x)) for x in nb]
        for label, occ in (("vacuum", [0] * N), ("mean occupation", typical_n)):
            X = np.zeros((2, m.d, 1), complex)
            X[0, np.ravel_multi_index(occ, m.q), 0] = 1
            prev = 0.0
            for per in (3.0, 6.5, 13.0):
                X = m.step(X, per / Om - prev); prev = per / Om
                psi = X[:, :, 0].reshape((2,) + m.q)
                bonds = []
                for k in range(1, N + 1):
                    left = int(np.prod(psi.shape[:k]))
                    s = np.linalg.svd(psi.reshape(left, -1), compute_uv=False) ** 2
                    tail = np.cumsum(s[::-1])[::-1]
                    chi = {f"{e:g}": int(np.searchsorted(-tail, -e)) for e in (1e-4, 1e-6)}
                    entropy = float(-(s[s > 1e-300] * np.log2(s[s > 1e-300])).sum())
                    bonds.append(dict(cut=k, chi=chi, entropy_bits=entropy, max_rank=int(min(left, psi.size // left))))
                res.append(dict(N=N, start=label, occupation=occ, periods=per, cutoffs=cuts, bonds=bonds))
                print(N, label, per, [(b["chi"]["0.0001"], round(b["entropy_bits"], 2)) for b in bonds], flush=True)
    save("schmidt", dict(results=res))


if __name__ == "__main__":
    {"validate": validate, "n4": n4, "n5": n5, "hybrid4": hybrid4, "schmidt": schmidt}[sys.argv[1]]()
