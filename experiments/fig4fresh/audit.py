# SPDX-License-Identifier: MIT
"""Reconstruct scores, check stored spin traces and bound missing thermal support."""
import json
from math import expm1, fsum, isclose, log1p, pi, prod, sqrt
from pathlib import Path
from statistics import stdev
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import predict as p
from verify_mixed import compare


def support(nbar, cutoff):
    """Trace, initial purity and squared HS norm of the omitted thermal state."""
    q = [x/(1+x) for x in nbar]
    mass = prod(1-r**(cutoff+1) for r in q)
    full = prod(1/(1+2*x) for x in nbar)
    missed = -expm1(fsum(log1p(-r**(2*cutoff+2)) for r in q))
    return mass, full*(1-missed), full*missed


def bracket(r, time, complete=None):
    """Completion under common evolution. None for an unbounded interval end."""
    mass, _, tail = support(r["nbar"], r["support"])
    if complete is None:
        delta, dim = 1-mass, None
    else:
        big, _, missing = support(complete["nbar"], complete["support"])
        delta, dim = big-mass, complete["dimension"]
        tail -= missing
    v = r[time]
    radius = delta * (sqrt(241/240) if time == "12" else 1)
    if time == "12":
        # Fock survival >= 1 - (pi*u)^2 through u=1/pi (bare periods).
        # Integrate only that initial piece of the triangular lag kernel.
        dim = min(dim or float("inf"), 1/(4/(3*pi*12)-1/(2*pi**2*12**2)))
    return dict(mixed=[1/(1/sqrt(v["mixed"]) + sqrt(tail))**2, v["mixed"]],
                component=[v["component"]+delta, None if dim is None else v["component"]+delta*dim],
                sd=[max(0., v["sd"]-radius), v["sd"]+radius])


def check_box(b):
    mass, purity, _ = support(b["nbar"], b["support"])
    if not isclose(mass, b["mass"], rel_tol=1e-12) or not isclose(
            purity, b["initial_purity"], rel_tol=1e-12):
        raise ValueError("Thermal support mismatch")
    z = b["trace"]
    if len(z) != 481 or max(map(abs, z)) > mass+1e-10:
        raise ValueError("Trace length or range")
    for step, field in ((2, "sd"), (1, "sd40")):
        if not isclose(stdev(z[::step]), b["12"][field], rel_tol=1e-12):
            raise ValueError("Trace SD mismatch")


def examine(folder):
    records = []
    for n, j, det in p.GRID:
        r, _ = p.record(folder, "t", n, j, det)
        lo, mid, hi = (r[b] for b in ("low", "bridge", "high"))
        for b in r.values():
            check_box(b)
        if (mid["nc"] != hi["nc"] or mid["support"] != lo["support"]
                or hi["support"] != p.HIGH[n] or lo["support"] != {2:16, 3:11}[n]):
            raise ValueError("Box mismatch")
        rec = dict(n=n, detuning_MHz=det)
        for t in p.HORIZONS:
            shell = bracket(mid, t, hi)
            for k, (left, right) in shell.items():
                if not left-1e-10 <= hi[t][k] <= right+1e-10:
                    raise ValueError(f"{n}, {det}, {t}, {k} outside support bracket")
            rec[t] = dict(shell=shell, thermal_completion=bracket(hi, t),
                          dynamics={k: mid[t][k]/lo[t][k]-1 for k in shell},
                          support={k: hi[t][k]/mid[t][k]-1 for k in shell})
        rec["sd_grid_change"] = hi["12"]["sd40"]/hi["12"]["sd"]-1
        rec["max_tol_change"] = max(abs(b["inf"][k+s]/b["inf"][k]-1) for b in r.values()
                                    for s in ("_fine", "_coarse") for k in ("mixed", "component", "sd"))
        rec["scaled_sd"] = hi["inf"]["sd"]*sqrt(hi["inf"]["mixed"])
        records.append(rec)
    return records


def verify():
    def saved(name):
        return json.loads((p.DATA / (name+".json")).read_bytes())
    folder = p.DATA / "runs"
    compare(saved("model"), {t: p.models(p.training(), t) for t in p.HORIZONS})
    compare(saved("predictions"), p.lock(folder, saved("model")))
    compare(saved("score"), p.score(folder, saved("predictions")))
    compare(saved("audit"), examine(folder))
    print("Training, predictions, paired scores, raw traces and support brackets verified.")


if __name__ == "__main__":
    if sys.argv[1:] == ["verify"]:
        verify()
    else:
        print(json.dumps(examine(p.DATA / "runs"), indent=1, allow_nan=False))
