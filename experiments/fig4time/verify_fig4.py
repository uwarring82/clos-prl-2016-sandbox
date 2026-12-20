# SPDX-License-Identifier: MIT
"""Offline check of Fig. 4(b) run records and all scores, OpenAI Codex, 2026-12-20.

Uses only the standard library. Recompute sample SDs and regressions from
saved traces and spectral summaries. Does not redo diagonalisation.
"""
from hashlib import sha256
import json
from math import fsum, isclose, log, prod, sqrt
from pathlib import Path
from statistics import stdev

ROOT = Path(__file__).resolve().parents[2]
PLAN = "notes/2026-12-20-fig4-time-plan.md"
BOXES = {1: (20, 30), 2: (16, 22), 3: (11, 12), 4: (5, 6)}
LIMITS = {"sd": .01, "d_component": .005, "d_mixed": .005}
TIMES = ("6", "12", "24")
PARAMS = {1: (.724, .73, [.8]), 2: (.707, .95, [.3, 1.]),
          3: (.707, 1.28, [.6, 1.1, .9]), 4: (.708, 1.37, [.7, 1., 1., 1.])}


def check(actual, expected, path):
    if isinstance(expected, dict) and actual.keys() == expected.keys():
        for key in expected:
            check(actual[key], expected[key], f"{path}/{key}")
    elif isinstance(expected, list) and len(actual) == len(expected):
        for i, item in enumerate(expected):
            check(actual[i], item, f"{path}/{i}")
    elif isinstance(expected, float) and isclose(actual, expected, rel_tol=2e-11, abs_tol=2e-13):
        return
    elif actual != expected:
        raise ValueError(f"{path}: {str(actual)[:100]} != {str(expected)[:100]}")


def read_run(path, inputs, n, det, nc):
    doc = json.loads(path.read_bytes())
    stamp = doc.pop("record_sha256")
    raw = json.dumps(doc, sort_keys=True, separators=(",", ":"), allow_nan=False)
    check(stamp, sha256(raw.encode()).hexdigest(), path)
    check(doc["input_sha256"], inputs, path)
    r = doc["result"]
    size = 2*(nc+1)**n
    check((r["n"], r["detuning_MHz"], r["nc"], r["dimension"], r["start"],
           r["samples_per_period"], r["tol_MHz"]), (n, det, nc, size, 1, 20, 1e-10), path)
    axial, drive, means = PARAMS[n]
    modes, eta = r["omega_MHz"], r["eta"]
    check((len(modes), len(eta), r["drive_MHz"], r["nbar"]), (n, n, drive, means), path)
    check(modes[0], axial, path)
    check(eta[0], .54/sqrt(n), path)
    check(fsum(e*e*f/axial for f, e in zip(modes, eta)), .54**2, path)
    ratios = [b/(1+b) for b in means]
    check(r["retained"], prod(1-q**(nc+1) for q in ratios), path)
    # Averaging a state cannot increase its purity. The minimum possible
    # mixed dimension is the inverse purity of the truncated product state.
    initial = prod((1+q)/(1-q)*(1-q**(nc+1))/(1+q**(nc+1)) for q in ratios)
    lower = {"d_component": 1., "d_mixed": initial}
    z = r["trace"]
    if len(z) != 481 or max(map(abs, z)) > 1+1e-9:
        raise ValueError(f"{path}: invalid spin trace")
    for tag in ("", "_fine", "_coarse"):
        levels = r["energy_groups"+tag]
        if not (1 < levels <= size and 0 < r["gap_groups"+tag] <= levels*(levels-1)//2
                and 0 < r["sd_inf"+tag] <= 1+1e-10):
            raise ValueError(f"{path}: invalid spectral summary")
    data = {k: {"inf": r[k+"_inf"]} for k in LIMITS}
    data["cadence"] = {"inf": r["sd_inf"]}
    for t, w in zip(TIMES, r["windows"], strict=True):
        check(w["length"], int(t), path)
        segment = z[:20*int(t)+1]
        data["sd"][t], data["cadence"][t] = stdev(segment), stdev(segment[::2])
        check(w["sd"], {"20": data["sd"][t], "10": data["cadence"][t]}, path)
        for k in lower:
            data[k][t] = w[k]
            if not lower[k]-1e-10 <= w[k] <= r[k+"_inf"]+1e-9 <= size+2e-9:
                raise ValueError(f"{path}: {k} outside inverse purity bounds")
    data["shift"] = {k: max(abs(r[k+"_inf_"+tag]-r[k+"_inf"])/r[k+"_inf"]
                            for tag in ("fine", "coarse")) for k in LIMITS}
    return data


def diagnostics(n, det, low, high):
    rel = {k: {t: abs(low[k][t]-v)/v for t, v in high[k].items()} for k in LIMITS}
    rel["cadence"] = {t: abs(high["cadence"][t]-high["sd"][t])/high["sd"][t] for t in TIMES}
    failed = {k: [t for t in values if values[t] > LIMITS.get(k, .01)] for k, values in rel.items()}
    return dict(n=n, detuning_MHz=det, relative_change=rel, max_relative_tol_shift=high["shift"],
                failed={k: v for k, v in failed.items() if v})


def rms(values):
    return sqrt(fsum(v*v for v in values)/len(values))


def models(rows, groups, sd):
    # Within-group centring makes intercepts orthogonal to the predictor.
    # Their contribution to each leverage is 1/group size. Deleted residuals
    # are ordinary residuals divided by (1 - leverage), no refitting needed.
    counts = [groups.count(g) for g in groups]

    def centered(k, t):
        a = [log(row[k][t]) for row in rows]
        sums = {g: fsum(x for x, j in zip(a, groups) if g == j) for g in set(groups)}
        return [v-sums[g]/c for v, g, c in zip(a, groups, counts)]

    ys = {t: centered(sd, t) for t in TIMES+("inf",)}
    base = {t: rms([v/(1-1/c) for v, c in zip(y, counts)]) for t, y in ys.items()}
    out = dict(intercept_only=dict(loo_log_rmse_by_sd_duration=base,
                                   loo_log_rmse=rms([base[t] for t in TIMES])))
    for k in ("d_component", "d_mixed"):
        fits = {t: {} for t in ys}
        errors = {"matched": [], "mismatched": [], "static": []}
        for u in ys:
            x = centered(k, u)
            xx = fsum(v*v for v in x)
            for t, y in ys.items():
                if t == "inf" and u != "inf":
                    continue
                p = -fsum(a*b for a, b in zip(x, y))/xx
                e = [(b+p*a)/(1-1/c-a*a/xx) for a, b, c in zip(x, y, counts)]
                fits[t][u] = dict(p=p, loo_log_rmse=rms(e))
                if t != "inf":
                    errors["static" if u == "inf" else "matched" if u == t else "mismatched"].extend(e)
        out[k] = dict(fits_by_sd_then_dimension_duration=fits,
                      loo_log_rmse={label: rms(e) for label, e in errors.items()})
    return out


def tier(pairs):
    ions = [n for n, _ in pairs]
    checks = [diagnostics(n, d, *pair) for (n, d), pair in pairs.items()]
    counts = {k: sum(k in r["failed"] for r in checks) for k in (*LIMITS, "cadence")}
    out = dict(settings=len(pairs), diagnostics=checks, failed_counts=counts, component_infinite_slopes={})
    for name, box, sd in (("primary", 1, "sd"), ("lower_cutoff", 0, "sd"), ("lower_rate", 1, "cadence")):
        rows = [pair[box] for pair in pairs.values()]
        slopes = out["component_infinite_slopes"][name] = {}
        scores = out if name == "primary" else out.setdefault(name, {})
        for fit, groups in (("ion_intercepts", ions), ("pooled", [0]*len(ions))):
            scores[fit] = models(rows, groups, sd)
            cells = scores[fit]["d_component"]["fits_by_sd_then_dimension_duration"]
            a, b = (cells[t]["inf"]["p"] for t in ("12", "inf"))
            slopes[fit] = dict(p12=a, p_inf=b, p12_minus_inf=a-b)
    return out


def main():
    directory = ROOT/"results/fig4time"
    plan = (ROOT/PLAN).read_bytes()
    inputs = {PLAN: sha256(plan).hexdigest()}
    check(inputs[PLAN], "ae0146f258efaa0059d217cbe0e92fc972e99a2d704894d438d7e58ee21851d6", PLAN)
    for line in plan.decode().split("```sha256\n")[1].split("```")[0].splitlines():
        digest, name = line.split()
        check(sha256((ROOT/name).read_bytes()).hexdigest(), digest, name)
        if not Path(name).name.startswith("test_"):
            inputs[name] = digest
    archive = json.loads((ROOT/"results/review/fig4.json").read_bytes())
    grid = sorted({(n, det) for n, det, *_ in archive["fit_rows"] if n in BOXES})
    check([sum(i == n for i, _ in grid) for n in BOXES], [11, 12, 4, 9], "grid")
    pairs, records = {}, {}
    for n, det in grid:
        pairs[n, det] = []
        for nc in BOXES[n]:
            path = directory/"runs"/f"n{n}_det{det:.2f}_nc{nc}.json"
            pairs[n, det].append(read_run(path, inputs, n, det, nc))
            records[path.name] = sha256(path.read_bytes()).hexdigest()
    check(sorted(p.name for p in (directory/"runs").glob("*.json")), sorted(records), "run files")
    report = dict(input_sha256=inputs, records=records, limits=LIMITS,
                  tier1=tier({k: v for k, v in pairs.items() if k[0] <= 3}),
                  tier2_including_four=tier(pairs))
    check(json.loads((directory/"score.json").read_bytes()), report, "score")
    # Post-hoc diagnostic of the leverage of the four-ion boxes.
    for index, label in enumerate(("lower", "higher")):
        ss = []
        for n in BOXES:
            x = [log(pair[index]["d_component"]["inf"])
                 for (ion, _), pair in pairs.items() if ion == n]
            mean = fsum(x) / len(x)
            ss.append(fsum((value-mean)**2 for value in x))
        print(f"Four-ion share of within-count log D variation ({label} box) {ss[-1]/fsum(ss):.3%}")
    print("Fig. 4(b) verified 72 records, 432 sample SDs and both tiers of scores.")


if __name__ == "__main__":
    main()
