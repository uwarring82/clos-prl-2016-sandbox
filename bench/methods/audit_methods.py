# SPDX-License-Identifier: MIT
"""Post-hoc PR #20 diagnostics. Run with python -I bench/methods/audit_methods.py."""
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from propagators import TABLE3, _uniform, thermal_weights  # noqa: E402
from extrapolate import calibration, estimate  # noqa: E402

# (inclusive cutoff, printed population) by ion count, Table II, arXiv:1509.07712v2.
# Fig. 1 uses nbar=1 for all modes. The other rows use Table III central values.
PRINTED = {
    "1b": {3: (10, .94)},
    "1c": {1: (20, 1.), 2: (20, 1.), 3: (20, 1.), 4: (12, .96), 5: (7, .72)},
    "2": {1: (20, 1.), 2: (20, 1.), 3: (11, .97), 4: (6, .72), 5: (4, .35)},
    "3a_micro": {1: (20, 1.), 2: (20, 1.), 3: (16, .99), 4: (8, .86), 5: (5, .46)},
    "3a_mean": {1: (20, 1.), 2: (20, 1.), 3: (9, .93), 4: (5, .62), 5: (3, .23)},
    "3b_std": {1: (20, 1.), 2: (20, 1.), 3: (9, .93), 4: (5, .62), 5: (3, .23)},
    "4": {1: (20, 1.), 2: (20, 1.), 3: (20, 1.), 4: (12, .96), 5: (7, .64)},
}


def coordinates():
    """Compare projected probability with the earlier population audit's x_c(1/2)."""
    out = []
    for row, settings in PRINTED.items():
        for n, (c, printed) in settings.items():
            nb = np.ones(n) if row.startswith("1") else np.array(TABLE3[n][2])
            q = nb / (1 + nb)
            x = float(np.prod(1 - q**((c+1)/2)))
            limit = 50 if n == 5 else 100
            xf = x / float(np.prod(1 - q**((limit+1)/2)))
            out.append(dict(row=row, N=n, cutoff=c, printed=printed,
                            thermal=float(np.prod(1-q**(c+1))),
                            sqrt_infinite=x, sqrt_finite=xf, limit=limit))
    return dict(cells=len(out),
                matches={k: sum(abs(r[k]-r["printed"]) < .005 for r in out)
                         for k in ("thermal", "sqrt_infinite", "sqrt_finite")}, rows=out)


def ranks(data):
    """At t=0 before the last two modes. Spin up is a product factor."""
    n = data["N"]
    b = data["runs"]["typical_converged"]
    q = tuple(c+1 for c in b["cutoffs"])
    amp = np.sqrt(thermal_weights(data["parameters"]["nbar"], q))
    occ = np.indices(q).reshape(n, -1)
    key = np.ravel_multi_index(occ, (30,)*n).astype(np.uint64)
    chi, cost = [], []
    for i in range(b["R"]):
        phase = _uniform(key*b["R"] + i, 7)
        state = (amp * np.exp(2j*np.pi*phase)).reshape(-1, q[-2]*q[-1])
        prob = np.linalg.svd(state, compute_uv=False)**2
        chi.append(1+int(np.searchsorted(np.cumsum(prob), 1-1e-4)))
        cost.append(float(prob[16:].sum()))
    return dict(R=b["R"], cut_after_mode=n-2, discarded_weight=1e-4,
                rank_range=[min(chi), max(chi)], tail16_range=[min(cost), max(cost)])


def gaps(data):
    runs = data["runs"]
    t = np.array(data["periods"])
    out = {}
    for key in runs:
        if key.startswith("hybrid") or key == "typical_converged":
            continue
        d = np.subtract(runs[key]["sz"], runs["typical_converged"]["sz"])
        out[key] = dict(max_abs=float(abs(d).max()), period=float(t[abs(d).argmax()]),
                        rms=float(np.mean(d*d)**.5),
                        fraction_sse_to_period3=float((d[t<=3]**2).sum() / np.dot(d, d)))
    return out


if __name__ == "__main__":
    files = [json.loads((HERE / "results" / f"n{n}.json").read_text()) for n in (4, 5)]
    out = dict(population=coordinates(),
               starting_ranks={d["N"]: ranks(d) for d in files},
               gaps={d["N"]: gaps(d) for d in files},
               hours_model={n: {k: estimate(n, calibration(), spectators=s)["hours"]
                            for k, s in (("spectator", True), ("full", False))}
                            for n in (6, 7, 8)})
    print(json.dumps(out, indent=1, allow_nan=False))
