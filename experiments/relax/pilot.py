# SPDX-License-Identifier: MIT
"""Replay only the four reported pilot settings. All windows include both endpoints."""

from hashlib import sha256
import json
from math import isclose, prod
from pathlib import Path
from statistics import stdev

ROOT = Path(__file__).resolve().parents[2]
MEANS = {2: [0.3, 1.0], 3: [0.6, 1.1, 0.9], 4: [0.7, 1.0, 1.0, 1.0], 5: [0.2, 1.0, 1.1, 0.7, 2.3]}


def thermal(n, cuts, retained):
    q = [m / (1 + m) for m in MEANS[n]]
    top = [r ** (c + 1) for r, c in zip(q, cuts, strict=True)]
    if not isclose(retained, prod(1 - v for v in top), rel_tol=1e-12):
        raise ValueError("Thermal mass mismatch")
    return prod(1 - v * v for v in top) / prod(1 + 2 * m for m in MEANS[n])


def windows(z, rate, mass, raw):
    """Trace starts at period 1. Retain the native grid and nested coarser grids."""
    if len(z) != 12 * rate + 1:
        raise ValueError("Unexpected trace length")
    out = {}
    for h in (10, 20, 40):
        if h > rate:
            continue
        row = {}
        for a in (1, 9):
            segment = z[(a - 1) * rate : (a + 3) * rate + 1 : rate // h]
            if len(segment) != 4 * h + 1:
                raise ValueError("Incomplete window")
            s = stdev(segment)
            row[f"{a}-{a+4}"] = dict(raw=s if raw else mass * s, box=s / mass if raw else s)
        out[str(h)] = row
    return out


def ed(n, khz, nc):
    if n in (2, 3):
        path = f"results/fig4fresh/runs/t{n}_0.json"
        r = json.loads((ROOT / path).read_bytes())
        h = r["boxes"]["high"]
        if (r["stage"], r["j"], h["support"]) != ("targets", 0, nc):
            raise ValueError(path)
        mass, rate = h["mass"], 40
        sd, d12, dinf = h["inf"]["sd"], h["12"]["mixed"], h["inf"]["mixed"]
        p = thermal(n, [nc] * n, mass)
        if not isclose(h["initial_purity"], p, rel_tol=1e-12):
            raise ValueError(path)
    else:
        path = "results/fig4time/runs/n4_det0.00_nc6.json"
        h = r = json.loads((ROOT / path).read_bytes())["result"]
        mass, rate = h["retained"], h["samples_per_period"]
        if (h["start"], rate) != (1.0, 20):
            raise ValueError(path)
        (w,) = [v for v in h["windows"] if v["length"] == 12]
        sd = mass * h["sd_inf"]
        d12, dinf = w["d_mixed"] / mass**2, h["d_mixed_inf"] / mass**2
        p = thermal(n, [nc] * n, mass)
    if (r["n"], r["detuning_MHz"], h["nc"], h["nbar"]) != (n, khz / 1000, nc, MEANS[n]):
        raise ValueError(path)
    return dict(
        n=n,
        kHz=khz,
        source=path,
        nc=nc,
        mass=mass,
        native_rate=rate,
        sd=windows(h["trace"][: 12 * rate + 1], rate, mass, raw=n in (2, 3)),
        sd_inf=dict(raw=sd, box=sd / mass),
        Q12_over_Qinf=dinf / d12,
        G12=p * d12,
        Ginf=p * dinf,
    )


def mps(n, folder, cuts):
    source = f"bench/methods/results/n{n}.json"
    path = f"bench/methods/results/mps/{folder}n{n}_96_2.json"
    data = (ROOT / source).read_bytes()
    base, r = json.loads(data), json.loads((ROOT / path).read_bytes())
    ref = base["runs"]["typical_converged"]
    if (
        r["source_sha256"] != sha256(data).hexdigest()
        or r["source"] != Path(source).name
        or r["reference"] != "typical_converged"
        or r["N"] != n
        or base["N"] != n
        or r["cap_per_spin"] != 96
        or r["substeps"] != 2
        or base["parameters"]["nbar"] != MEANS[n]
        or r["cutoffs"] != cuts
        or ref["cutoffs"] != cuts
        or len(base["periods"]) != 131
        or any(abs(t - i / 10) > 1e-12 for i, t in enumerate(base["periods"]))
    ):
        raise ValueError(path)
    mass = ref["retained"]
    thermal(n, cuts, mass)
    return dict(
        n=n,
        kHz=0,
        source=path,
        reference=source,
        cutoffs=cuts,
        mass=mass,
        native_rate=10,
        sd=windows(r["sz"][10:], 10, mass, raw=False),
    )


if __name__ == "__main__":
    report = dict(
        ddof=1,
        endpoints="inclusive",
        rate_unit="intervals per bare drive period",
        ed=[ed(2, 53, 22), ed(3, 63, 12), ed(4, 0, 6)],
        mps=[
            mps(n, f, c)
            for n, c in ((4, [9, 11, 11, 11]), (5, [5, 11, 12, 9, 21]))
            for f in ("", "phase-audit/")
        ],
    )
    print(json.dumps(report, indent=1, allow_nan=False))
