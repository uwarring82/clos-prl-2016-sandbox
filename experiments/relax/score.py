# SPDX-License-Identifier: MIT
"""Fixed contrasts, including an explicit check for late rebounds."""

from hashlib import sha256
import json
from math import isclose, log, prod, sqrt
from pathlib import Path
from statistics import geometric_mean, fmean
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reference import RATES, STARTS, windows
from run import CUTS, KHZ, NOTE, ROOT, TOLS, ed

CASES = {
    "primary": ("high", 20, "central"),
    "low": ("low", 20, "central"),
    "bridge": ("bridge", 20, "central"),
    "dense": ("high", 40, "central"),
    "fine": ("high", 20, "fine"),
    "coarse": ("high", 20, "coarse"),
}


def reduce_box(box, rate, tol):
    inf = box["limits"][tol]
    ref = sqrt(inf["var4"][str(rate)])
    if min(ref, inf["sd"], inf["Q"]) <= 0:
        raise ValueError("Degenerate reference, cannot score")
    result = windows(box["trace"][:: max(RATES) // rate], rate, inf["mean"])
    for row in result["local"].values():
        row["over_stationary"] = row["sd"] / ref
        row["over_inf"] = row["sd"] / inf["sd"]
    return dict(
        **result,
        reference=ref,
        sd_inf=inf["sd"],
        mean_inf=inf["mean"],
        B=1 / box["initial_purity"],
        mass=box["mass"],
        gain={k: box["initial_purity"] / v for k, v in {**box["Q"], "inf": inf["Q"]}.items()},
        Q12_excess=box["Q"]["12"] / inf["Q"] - 1,
    )


def assess(rows):
    if set(rows) != set(KHZ):
        raise ValueError("Need every matched detuning")
    base = [rows[d]["local"]["9"]["over_stationary"] for d in KHZ]
    anchor = geometric_mean(base)
    before = fmean(abs(log(x)) for x in base)
    by_start = {}
    for start in STARTS:
        after = [rows[d]["local"][str(start)]["over_stationary"] for d in KHZ]
        ratios = [y / x for x, y in zip(base, after, strict=True)]
        distance = fmean(abs(log(y)) for y in after)
        ratio = geometric_mean(ratios)
        falling = sum(v < 1 for v in ratios)
        by_start[str(start)] = dict(
            over_stationary=geometric_mean(after),
            over_start9=ratio,
            falling=falling,
            distance=distance,
            qualifies=anchor >= 1.2 and ratio <= 0.9 and falling >= 4 and distance < before,
        )
    passed = by_start["21"]["qualifies"]
    late = sum(by_start[str(a)]["qualifies"] for a in STARTS if a >= 21)
    return dict(
        continued_decline=passed,
        qualifying_late_windows=late,
        sustained=passed and late >= 5 and by_start["45"]["qualifies"],
        starts=by_start,
        within_one_percent=sum(abs(r["Q12_excess"]) <= 0.01 for r in rows.values()),
    )


def slopes(rows):
    """Descriptive slope across N=2,3,4 at each shared detuning."""

    def exponent(group, extract):
        x = [log(r["B"]) for r in group]
        y = [log(extract(r)) for r in group]
        return -sum((a - fmean(x)) * (b - fmean(y)) for a, b in zip(x, y, strict=True)) / sum(
            (a - fmean(x)) ** 2 for a in x
        )

    out = {}
    for d in KHZ:
        g = [rows[n][d] for n in (2, 3, 4)]
        out[d] = dict(
            local={a: exponent(g, lambda r: r["local"][str(a)]["sd"]) for a in STARTS},
            spans12={a: exponent(g, lambda r: r["spans12"][str(a)]) for a in (1, 13, 25, 37)},
            infinite=exponent(g, lambda r: r["sd_inf"]),
        )
    return out


def load(folder):
    digest = sha256((ROOT / "notes" / (NOTE + ".md")).read_bytes()).hexdigest()
    records, hashes = {}, {}
    for n, (lo, hi) in CUTS.items():
        records[n] = {}
        for d in KHZ:
            name = f"n{n}_{d}.json"
            data = (folder / name).read_bytes()
            r = json.loads(data)
            _, drive, means = ed.TABLE3[n]
            if (
                (r["n"], r["kHz"], r["rate"], r["protocol_sha256"], r["tolerance_MHz"])
                != (n, d, max(RATES), digest, TOLS)
                or r["drive_MHz"] != drive
                or r["nbar"] != means
            ):
                raise ValueError(f"Wrong setting in {name}")
            for b, nc, s in (("low", lo, lo), ("high", hi, hi), ("bridge", hi, lo)):
                v = r["boxes"][b]
                mass = prod(1 - (m / (1 + m)) ** (s + 1) for m in means)
                if (v["nc"], v["support"], len(v["trace"])) != (
                    nc,
                    s,
                    48 * max(RATES) + 1,
                ) or not isclose(v["mass"], mass, rel_tol=1e-12):
                    raise ValueError(f"Wrong support or trace in {name}")
            records[n][d] = r["boxes"]
            hashes[name] = sha256(data).hexdigest()
    return records, hashes


def score(folder):
    data, hashes = load(folder)
    out = {}
    for label, (box, rate, tol) in CASES.items():
        rows = {
            n: {d: reduce_box(v[box], rate, tol) for d, v in group.items()} for n, group in data.items()
        }
        out[label] = dict(
            rows=rows,
            summary={n: assess(group) for n, group in rows.items()},
            descriptive_exponents=slopes(rows),
        )
    verdicts = [case["summary"][4]["continued_decline"] for case in out.values()]
    return dict(records=hashes, primary_n4=verdicts[0], sensitive=len(set(verdicts)) > 1, cases=out)


if __name__ == "__main__":
    print(json.dumps(score(Path(sys.argv[1])), indent=1, allow_nan=False))
