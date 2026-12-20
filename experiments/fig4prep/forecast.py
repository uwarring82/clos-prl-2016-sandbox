# SPDX-License-Identifier: MIT
"""Freeze preparation forecasts from existing spin records only. No evolution."""

from hashlib import sha256
import json
from math import exp, fsum, isclose, log, prod
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/fig4prep"
CUT = {1: 30, 2: 22, 3: 12, 4: 6}
TIMES = ("inf", "12")
ARMS = {
    "half2": (2, [0.15, 0.5]),
    "double2": (2, [0.6, 2.0]),
    "half3": (3, [0.3, 0.55, 0.45]),
    "swap2": (2, [1.0, 0.3]),
}
PRIMARY = ("half2", "double2", "half3")


def thermal(means, nc):
    """Use raw geometric weights. The full baseline needs no truncation."""
    q = [x / (1 + x) for x in means]
    full = prod(1 + 2 * x for x in means)
    mass = prod(1 - r ** (nc + 1) for r in q)
    purity = prod(1 - r ** (2 * nc + 2) for r in q) / full
    return dict(
        nbar=means, nc=nc, mass=mass, purity=purity, B=1 / purity, B_box=mass**2 / purity, B_full=full
    )


def row(n, det, prep, values, path):
    return dict(
        n=n,
        kHz=round(det * 1000),
        source=path,
        prep=prep,
        **{t: dict(sd=s, G=d / prep["B"]) for t, (s, d) in values.items()},
    )


def archive():
    """Recover raw quantities from both archive conventions."""
    old = ROOT / "results/fig4time"
    fresh = ROOT / "results/fig4fresh/runs"
    records = json.loads((old / "score.json").read_bytes())["records"]
    rows = []
    for name, digest in sorted(records.items()):
        path = old / "runs" / name
        raw = path.read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(name)
        r = json.loads(raw)["result"]
        n = r["n"]
        if r["nc"] != CUT[n]:
            continue
        prep = thermal(r["nbar"], CUT[n])
        m = r["retained"]
        if not isclose(m, prep["mass"], rel_tol=1e-12):
            raise ValueError("Mass mismatch")
        (win,) = [v for v in r["windows"] if v["length"] == 12]
        values = {
            "inf": (r["sd_inf"] * m, r["d_mixed_inf"] / m**2),
            "12": (win["sd"]["20"] * m, win["d_mixed"] / m**2),
        }
        rows.append(row(n, r["detuning_MHz"], prep, values, str(path.relative_to(ROOT))))
    for n in (2, 3):
        for j in range(10):
            path = fresh / f"t{n}_{j}.json"
            r = json.loads(path.read_bytes())
            h = r["boxes"]["high"]
            prep = thermal(h["nbar"], CUT[n])
            if (r["n"], r["j"], h["nc"]) != (n, j, CUT[n]) or not isclose(
                h["initial_purity"], prep["purity"], rel_tol=1e-12
            ):
                raise ValueError(path.name)
            values = {t: (h[t]["sd"], h[t]["mixed"]) for t in TIMES}
            rows.append(row(n, r["detuning_MHz"], prep, values, str(path.relative_to(ROOT))))
    if len({(r["n"], r["kHz"]) for r in rows}) != 56 or [
        sum(r["n"] == n for r in rows) for n in CUT
    ] != [11, 22, 14, 9]:
        raise ValueError("Bad training grid")
    return rows


def fit(rows, t, mode="both", normalise=False):
    """Unweighted OLS log s = a - b log B - g log G."""
    x = np.log([r["prep"]["B_box" if normalise else "B"] for r in rows])
    z = np.log([r[t]["G"] for r in rows])
    y = np.log([r[t]["sd"] / (r["prep"]["mass"] if normalise else 1) for r in rows])
    cols = {"both": [-x, -z], "B_only": [-x], "G_only": [-z], "tied": [-x - z]}[mode]
    A = np.column_stack([np.ones(len(rows)), *cols])
    theta, _, rank, _ = np.linalg.lstsq(A, y, rcond=None)
    if rank != A.shape[1]:
        raise ValueError("Singular fit")
    residual = y - A @ theta
    cov = np.linalg.inv(A.T @ A) * (residual @ residual) / (len(rows) - rank)
    return dict(
        n=len(rows),
        a=float(theta[0]),
        b=0.0 if mode == "G_only" else float(theta[1]),
        g=0.0 if mode == "B_only" else float(theta[-1]),
        naive_se=np.sqrt(np.diag(cov)).tolist(),
    )


def arm_records(rows, models):
    result = []
    for arm, (n, means) in ARMS.items():
        new = thermal(means, CUT[n])
        for r in rows:
            if r["n"] != n or "fig4fresh/" not in r["source"]:
                continue
            ratio = new["B"] / r["prep"]["B"]
            fields = {}
            for t in TIMES:
                m = models[t]["both"]
                s0, g0 = r[t]["sd"], r[t]["G"]
                # Before observing G', the conditional SD forecast is C * (G')^(-g).
                fields[t] = dict(
                    s0=s0,
                    G0=g0,
                    fixed_gain_sd=s0 * ratio ** (-m["b"]),
                    C=s0 * ratio ** (-m["b"]) * g0 ** m["g"],
                )
            result.append(dict(arm=arm, kHz=r["kHz"], reference=r["source"], B_ratio=ratio, **fields))
    return result


def five(rows, models):
    review = json.loads((ROOT / "results/review/fig4.json").read_bytes())
    det = sorted({round(1000 * r[1]) for r in review["fit_rows"] if r[0] == 5 and r[2] > 25})
    if det != [200, 300, 600, 900, 1200, 1400, 1600]:
        raise ValueError("Unexpected high-dimension settings")
    means = [0.2, 1.0, 1.1, 0.7, 2.3]
    b = prod(1 + 2 * x for x in means)
    out = dict(nbar=means, B_full=b, kHz=det)
    for t in TIMES:
        gains = [r[t]["G"] for r in rows]
        centre = exp(fsum(map(log, gains)) / len(gains))
        bounds = [340.0, 600.0] if t == "inf" else [b * min(gains), b * max(gains)]
        m = models[t]["both"]
        out[t] = dict(
            D_range=bounds,
            G_range=[d / b for d in bounds],
            G_centre=centre,
            D_centre=centre * b,
            sd_at_centre=exp(m["a"]) * b ** (-m["b"]) * centre ** (-m["g"]),
        )
    return out


def freeze():
    rows = archive()
    train = [r for r in rows if r["n"] != 1]
    fits = {}
    for t in TIMES:
        fits[t] = {m: fit(train, t, m) for m in ("both", "B_only", "G_only", "tied")}
        fits[t]["without_four"] = fit([r for r in train if r["n"] < 4], t)
        fits[t]["normalised"] = fit(train, t, normalise=True)
    by_count = {}
    for n in CUT:
        group = [r for r in rows if r["n"] == n]
        g = [r["inf"]["G"] for r in group]
        ratio = [r["12"]["sd"] / r["inf"]["sd"] for r in group]
        by_count[str(n)] = dict(
            settings=len(g),
            prep=group[0]["prep"],
            G_inf=[min(g), max(g)],
            sd12_over_inf=[min(ratio), max(ratio)],
        )
    return dict(
        training=by_count,
        models=fits,
        arms={k: thermal(v, CUT[n]) for k, (n, v) in ARMS.items()},
        forecasts=arm_records(rows, fits),
        five=five(train, fits),
        records={r["source"]: sha256((ROOT / r["source"]).read_bytes()).hexdigest() for r in rows},
    )


if __name__ == "__main__":
    print(json.dumps(freeze(), indent=1, allow_nan=False))
