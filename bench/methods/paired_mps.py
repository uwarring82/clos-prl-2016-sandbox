# SPDX-License-Identifier: MIT
"""Same initial Fock vector on each full PR #20 box. No thermal sampling."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from mps import evolve  # noqa: E402
from propagators import SpinModes  # noqa: E402


def paired(n):
    data = json.loads((HERE / "results" / f"n{n}.json").read_text())
    p = data["parameters"]
    cuts = data["runs"]["typical_converged"]["cutoffs"]
    m = SpinModes(p["omega"], p["eta"], p["Om"], cuts)
    occ = [round(x) for x in p["nbar"]]
    periods = np.array(data["periods"])
    times = periods / p["Om"]
    # Independent state-vector propagation only at the three Schmidt checkpoints.
    select = np.array([30, 65, 130])
    state = np.zeros((2, m.d, 1), complex)
    state[0, np.ravel_multi_index(occ, m.q), 0] = 1.
    start = time.perf_counter()
    ref, norms, prev = [], [], 0.
    for t in times[select]:
        state = m.step(state, t - prev)
        ref.append(float(m.sz(state)[0]))
        norms.append(float(np.vdot(state, state).real))
        prev = t
    out = dict(N=n, cutoffs=cuts, occupation=occ, dimension=m.dim,
               periods=periods[select].tolist(), chebyshev=ref, norm2=norms,
               chebyshev_seconds=time.perf_counter()-start, mps=[])
    initial = [np.eye(q)[:, [k]] for q, k in zip(m.q, occ)]
    for cap, substeps in ((16, 1), (32, 1), (32, 2)):
        start = time.perf_counter()
        z, norm, stats = evolve(p["omega"], p["eta"], p["Om"], initial, times,
                                cap=cap, substeps=substeps)
        out["mps"].append(dict(cap_per_spin=cap, substeps=substeps,
                               sz=z[select].tolist(), max_gap=float(abs(z[select]-ref).max()),
                               max_norm2_drift=float(abs(norm-1).max()), stats=asdict(stats),
                               seconds=time.perf_counter()-start))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=[4, 5])
    print(json.dumps(paired(parser.parse_args().n), indent=1, allow_nan=False))
