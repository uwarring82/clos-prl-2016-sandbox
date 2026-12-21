# SPDX-License-Identifier: MIT
"""Independent checks of the scored relaxation study.

rescore  Recompute every window statistic, rule quantity and verdict from the run
         records with NumPy alone and compare with the saved frozen score.
replay   Rebuild one four-ion setting with the pinned complex Hamiltonian and a
         complex eigensolver, and compare the trace on windows 9 and 21.
"""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "numerics"), str(ROOT / "bench/methods")]
from chain import modes
from clos_ed import hamiltonian
from propagators import TABLE3

OUT = ROOT / "results/relax"
KHZ = (57, 257, 457, 657, 857)
STARTS = range(1, 46, 4)
CASES = dict(primary=("high", 20, "central"), low=("low", 20, "central"), bridge=("bridge", 20, "central"),
             dense=("high", 40, "central"), fine=("high", 20, "fine"), coarse=("high", 20, "coarse"))
REPLAY = 657


def gmean(x):
    return float(np.exp(np.mean(np.log(x))))


def rescore():
    saved = json.loads((OUT / "score.json").read_bytes())
    worst, verdicts = 0.0, {}
    for case, (box, rate, tol) in CASES.items():
        for n in (1, 2, 3, 4):
            R = {}
            for d in KHZ:
                b = json.loads((OUT / "runs" / f"n{n}_{d}.json").read_bytes())["boxes"][box]
                z = np.array(b["trace"])[:: 40 // rate]
                ref = np.sqrt(b["limits"][tol]["var4"][str(rate)])
                R[d] = {a: z[(a - 1) * rate : (a + 3) * rate + 1].std(ddof=1) / ref for a in STARTS}
                row = saved["cases"][case]["rows"][str(n)][str(d)]
                worst = max(worst, *(abs(R[d][a] - row["local"][str(a)]["over_stationary"]) for a in STARTS))
            base = [R[d][9] for d in KHZ]
            ok = {}
            for a in STARTS:
                after = [R[d][a] for d in KHZ]
                ratios = [y / x for x, y in zip(base, after)]
                ok[a] = bool(gmean(base) >= 1.2 and gmean(ratios) <= 0.9 and sum(r < 1 for r in ratios) >= 4
                             and np.mean(np.abs(np.log(after))) < np.mean(np.abs(np.log(base))))
                s = saved["cases"][case]["summary"][str(n)]["starts"][str(a)]
                worst = max(worst, abs(gmean(after) - s["over_stationary"]), abs(gmean(ratios) - s["over_start9"]))
                if ok[a] != s["qualifies"]:
                    raise ValueError("Window qualification differs")
            late = sum(ok[a] for a in STARTS if a >= 21)
            mine = (ok[21], late, bool(ok[21] and late >= 5 and ok[45]))
            s = saved["cases"][case]["summary"][str(n)]
            if mine != (s["continued_decline"], s["qualifying_late_windows"], s["sustained"]):
                raise ValueError("Verdict differs")
            verdicts[f"{case}_n{n}"] = mine
    if worst > 1e-12:
        raise ValueError("Score replay differs")
    return dict(max_abs_difference=worst, verdicts=verdicts)


def replay(khz=REPLAY, nc=6):
    axial, drive, nbar = TABLE3[4]
    ratio, b = modes(4)
    h = hamiltonian(4, nc, axial * ratio, 0.54, drive, khz / 1000, weights=b)
    m = len(h) // 2
    w = np.ones(1)
    for mean in nbar:
        w = np.kron(w, (mean / (1 + mean)) ** np.arange(nc + 1) / (1 + mean))
    energy, v = eigh(h)
    up = v[:m]
    rho = up.conj().T @ (w[:, None] * up)
    sz = 2 * up.conj().T @ up - np.eye(2 * m)
    weight = rho * sz.T
    saved = np.array(json.loads((OUT / "runs" / f"n4_{khz}.json").read_bytes())["boxes"]["high"]["trace"])
    out = dict(kHz=khz, dimension=2 * m)
    for a in (9, 21):
        index = np.arange((a - 1) * 40, (a + 3) * 40 + 1)
        t = (1 + index / 40) / drive
        phase = np.exp(-2j * np.pi * np.outer(energy, t))
        z = np.einsum("it,it->t", phase, weight @ phase.conj()).real
        out[str(a)] = dict(trace_max_abs=float(np.abs(z - saved[index]).max()),
                           sd_rel=float(z[::2].std(ddof=1) / saved[index][::2].std(ddof=1) - 1))
    pair = np.abs(weight) ** 2
    record = json.loads((OUT / "runs" / f"n4_{khz}.json").read_bytes())["boxes"]["high"]["limits"]["central"]
    out["sd_inf_rel"] = float(np.sqrt(pair.sum() - pair.trace()) / record["sd"] - 1)
    out["mean_inf_abs"] = float(abs(weight.trace().real - record["mean"]))
    return out


if __name__ == "__main__":
    result = dict(rescore=rescore(), replay=replay())
    r = result["replay"]
    if max(r["9"]["trace_max_abs"], r["21"]["trace_max_abs"]) > 1e-9 or abs(r["sd_inf_rel"]) > 1e-6:
        raise SystemExit("Independent replay outside tolerance")
    print(json.dumps(result, indent=1, allow_nan=False))
