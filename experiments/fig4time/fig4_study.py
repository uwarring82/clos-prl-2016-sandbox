# SPDX-License-Identifier: MIT
"""Run the Fig. 4(b) ED study one finite box at a time and score complete tiers.

python -I experiments/fig4time/fig4_study.py run DIR --ions 1 2 3 --jobs 2
python -I experiments/fig4time/fig4_study.py score DIR --through 3
python -I experiments/fig4time/fig4_study.py run DIR --ions 4 --shard 0 1
python -I experiments/fig4time/fig4_study.py score DIR --through 4

Shards partition sorted (N, detuning) pairs, keeping both boxes together.
The score command prints JSON on stdout and never launches a simulation.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
ARCHIVE = "results/review/fig4.json"
ARCHIVE_SHA = "1abf92e6fdb80269adae29205e55b7117853edcae2e9862d074323124792ece0"
INPUTS = (ARCHIVE, "notes/2026-12-20-fig4-time-plan.md",
          "experiments/fig4time/fig4_study.py", "experiments/fig4time/fig4_ed.py",
          "numerics/clos_ed.py", "numerics/chain.py", "bench/methods/propagators.py")
BOXES = {1: (20, 30), 2: (16, 22), 3: (11, 12), 4: (5, 6)}
LENGTHS = (6, 12, 24)
RATES = (10, 20)
START = 1.0
TOL = 1e-10
LIMIT = {"sd": 0.01, "d_component": 0.005, "d_mixed": 0.005}
DIMENSIONS = ("d_component", "d_mixed")


def inputs():
    digests = {name: sha256((ROOT / name).read_bytes()).hexdigest() for name in INPUTS}
    if digests[ARCHIVE] != ARCHIVE_SHA:
        raise ValueError("Fig. 4 selection source changed")
    archive = json.loads((ROOT / ARCHIVE).read_bytes())
    # Only the support of the historical settings enters the calculation.
    settings = sorted({(n, det) for n, det, *_ in archive["fit_rows"] if n in BOXES})
    if [sum(n == i for n, _ in settings) for i in BOXES] != [11, 12, 4, 9]:
        raise ValueError("Wrong number of distinct settings")
    return settings, digests


def revision():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True,
                                       stderr=subprocess.DEVNULL).strip()
    try:
        if not git("status", "--porcelain", "--", *INPUTS):
            git("ls-files", "--error-unmatch", "--", *INPUTS)
            return git("rev-parse", "--short=12", "HEAD")
    except (OSError, subprocess.CalledProcessError):
        return None


def filename(n, det, nc):
    return f"n{n}_det{det:.2f}_nc{nc}.json"


def checksum(record):
    data = json.dumps(record, sort_keys=True, allow_nan=False, separators=(",", ":"))
    return sha256(data.encode()).hexdigest()


def validate(row, n, det, nc):
    if (row["n"], row["detuning_MHz"], row["nc"], row["dimension"]) != (
            n, det, nc, 2 * (nc + 1)**n):
        raise ValueError("ED setting changed")
    if row["start"] != START or row["tol_MHz"] != TOL or row["samples_per_period"] != max(RATES):
        raise ValueError("ED clock or tolerance changed")
    trace = np.asarray(row["trace"])
    if trace.shape != (max(LENGTHS)*max(RATES)+1,) or not np.all(np.abs(trace) <= 1+1e-9):
        raise ValueError("Invalid trace")
    values = [row[k + "_inf"] for k in LIMIT]
    for length, window in zip(LENGTHS, row["windows"], strict=True):
        if window["length"] != length or set(window["sd"]) != set(map(str, RATES)):
            raise ValueError("Window changed")
        values.extend(window[key] for key in DIMENSIONS)
        for rate in RATES:
            sd = window["sd"][str(rate)]
            values.append(sd)
            series = trace[:length*max(RATES)+1:max(RATES)//rate]
            np.testing.assert_allclose(sd, np.std(series, ddof=1), rtol=1e-11, atol=1e-13)
    if not (np.all(np.isfinite(values)) and min(values) > 0):
        raise ValueError("Every log-fit ordinate and abscissa must be finite and positive")


def load(path, n, det, nc, digests):
    payload = json.loads(path.read_bytes())
    stamp = payload.pop("record_sha256")
    if payload["input_sha256"] != digests or checksum(payload) != stamp:
        raise ValueError(f"{path.name}: run record or inputs changed")
    row = payload["result"]
    validate(row, n, det, nc)
    return row


def save(path, record):
    """Publish a complete file exclusively. A pre-existing record is never replaced."""
    doc = dict(record, record_sha256=checksum(record))
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
        try:
            f.write((json.dumps(doc, allow_nan=False, indent=1) + "\n").encode())
            f.flush()
            os.fsync(f.fileno())
            os.link(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)


def trial(job):
    n, det, nc, out, digests, commit = job
    path = out / filename(n, det, nc)
    if path.exists():
        load(path, n, det, nc, digests)
        return f"{path.name} verified"
    from fig4_ed import solve
    started, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    row = solve(n, nc, det, lengths=LENGTHS, rates=RATES, start=START, tol=TOL)
    elapsed = time.perf_counter() - clock
    validate(row, n, det, nc)
    save(path, dict(started_utc=started, elapsed_s=elapsed, revision=commit,
                    input_sha256=digests, platform=platform.system(), arch=platform.machine(),
                    python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                    threads={k: os.environ.get(k) for k in
                             ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")},
                    result=row))
    return f"{path.name} {elapsed:.2f} s"


def regression(n, dimension, sd, within):
    """Drop the whole setting for each prediction. None gives intercepts alone."""
    n = np.asarray(n)
    y = np.log(sd)
    design = (n[:, None] == np.unique(n)) if within else np.ones((len(n), 1))
    if dimension is not None:
        design = np.column_stack((design, -np.log(dimension)))
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(design)):
        raise ValueError("Non-finite log data")

    def fit(mask):
        beta, _, rank, _ = np.linalg.lstsq(design[mask], y[mask], rcond=None)
        if rank != design.shape[1]:
            raise ValueError("Singular regression or leave-one-setting-out fold")
        return beta

    errors = [design[i] @ fit(np.arange(len(n)) != i) - y[i] for i in range(len(n))]
    result = dict(loo_log_rmse=float(np.sqrt(np.mean(np.square(errors)))))
    if dimension is not None:
        result["p"] = float(fit(slice(None))[-1])
    return result


def observables(row, rate):
    values = {k: {"inf": row[k + "_inf"]} for k in LIMIT}
    for w in row["windows"]:
        t = str(w["length"])
        values["sd"][t] = w["sd"][str(rate)]
        for k in DIMENSIONS:
            values[k][t] = w[k]
    return values


def compare_boxes(lo, hi):
    """Change divided by the finer value. Keep failures in every fit."""
    high, low = (observables(r, max(RATES)) for r in (hi, lo))
    coarse = observables(hi, min(RATES))
    changes = {key: {t: abs(low[key][t]/v - 1) for t, v in vals.items()}
               for key, vals in high.items()}
    changes["cadence"] = {t: abs(coarse["sd"][t]/v - 1)
                           for t, v in high["sd"].items() if t != "inf"}
    failed = {k: [t for t, diff in vals.items() if diff > LIMIT.get(k, LIMIT["sd"])]
              for k, vals in changes.items()}
    tol_shift = {k: max(abs(hi[k + "_inf_" + tag]/hi[k + "_inf"]-1)
                        for tag in ("fine", "coarse")) for k in LIMIT}
    return dict(n=hi["n"], detuning_MHz=hi["detuning_MHz"], relative_change=changes,
                max_relative_tol_shift=tol_shift, failed={k: v for k, v in failed.items() if v})


def models(rows, rate, within):
    """Each finite SD duration crosses all three predictor durations plus infinity."""
    ions = np.array([r["n"] for r in rows])
    data = [observables(row, rate) for row in rows]
    times = list(map(str, LENGTHS))
    # Predict the held-out log SD from the other settings in its ion group
    # (all other settings for the pooled fit). Aggregate finite durations only.
    baseline = {t: regression(ions, None, [r["sd"][t] for r in data], within)["loo_log_rmse"]
                for t in times + ["inf"]}
    out = dict(intercept_only=dict(
        loo_log_rmse_by_sd_duration=baseline,
        loo_log_rmse=float(np.sqrt(np.mean([baseline[t]**2 for t in times])))))
    for kind in DIMENSIONS:
        scores = {"matched": [], "mismatched": [], "static": []}
        fits = {}
        for t in times + ["inf"]:
            y = [r["sd"][t] for r in data]
            fits[t] = {}
            for u in times + ["inf"] if t != "inf" else ["inf"]:
                x = [r[kind][u] for r in data]
                fit = regression(ions, x, y, within)
                fits[t][u] = fit
                if t != "inf":
                    label = "static" if u == "inf" else "matched" if u == t else "mismatched"
                    scores[label].append(fit["loo_log_rmse"])
        # All cells have exactly the same number of settings. Pool squared errors.
        pooled = {k: float(np.sqrt(np.mean(np.square(v)))) for k, v in scores.items()}
        out[kind] = dict(fits_by_sd_then_dimension_duration=fits, loo_log_rmse=pooled)
    return out


def slopes(rows, rate):
    n = np.array([row["n"] for row in rows])
    d = [row["d_component_inf"] for row in rows]
    obs = [observables(row, rate)["sd"] for row in rows]
    estimates = {}
    for label, within in (("ion_intercepts", True), ("pooled", False)):
        p12, pinf = (regression(n, d, [v[t] for v in obs], within)["p"] for t in ("12", "inf"))
        estimates[label] = dict(p12=p12, p_inf=pinf, p12_minus_inf=p12-pinf)
    return estimates


def summarize(pairs):
    low, high = map(list, zip(*pairs, strict=True))
    checks = [compare_boxes(lo, hi) for lo, hi in pairs]
    return dict(settings=len(pairs), diagnostics=checks,
                failed_counts={k: sum(k in r["failed"] for r in checks)
                                for k in (*LIMIT, "cadence")},
                component_infinite_slopes=dict(primary=slopes(high, max(RATES)),
                                               lower_cutoff=slopes(low, max(RATES)),
                                               lower_rate=slopes(high, min(RATES))),
                ion_intercepts=models(high, max(RATES), True),
                pooled=models(high, max(RATES), False),
                lower_cutoff=dict(ion_intercepts=models(low, max(RATES), True),
                                  pooled=models(low, max(RATES), False)),
                lower_rate=dict(ion_intercepts=models(high, min(RATES), True),
                                pooled=models(high, min(RATES), False)))


def score(out, through, settings, digests):
    pairs, records = [], {}
    for n, det in settings:
        if n > through:
            continue
        pair = []
        for nc in BOXES[n]:
            path = out / filename(n, det, nc)
            pair.append(load(path, n, det, nc, digests))
            records[path.name] = sha256(path.read_bytes()).hexdigest()
        pairs.append(pair)
    result = dict(input_sha256=digests, records=records, limits=LIMIT,
                  tier1=summarize([pair for pair in pairs if pair[0]["n"] <= 3]))
    if through == 4:
        result["tier2_including_four"] = summarize(pairs)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="action", required=True)
    run = commands.add_parser("run")
    run.add_argument("out", type=Path)
    run.add_argument("--ions", type=int, nargs="+", choices=list(BOXES), required=True)
    run.add_argument("--jobs", type=int, default=1)
    run.add_argument("--shard", type=int, nargs=2, default=(0, 1), metavar=("INDEX", "TOTAL"))
    report = commands.add_parser("score")
    report.add_argument("out", type=Path)
    report.add_argument("--through", choices=[3, 4], type=int, required=True)
    args = parser.parse_args()
    settings, digests = inputs()
    if args.action == "score":
        print(json.dumps(score(args.out, args.through, settings, digests), indent=1, allow_nan=False))
        return
    index, total = args.shard
    selected = [(n, det) for n, det in settings if n in args.ions]
    if not 0 <= index < total <= len(selected) or args.jobs < 1:
        parser.error("Use positive jobs and 0 <= INDEX < TOTAL <= number of settings")
    args.out.mkdir(exist_ok=True, parents=True)
    commit = revision()
    jobs = [(n, det, nc, args.out, digests, commit)
            for n, det in selected[index::total] for nc in BOXES[n]]
    if args.jobs == 1:
        for job in jobs:
            print(trial(job), flush=True)
    else:
        with ProcessPoolExecutor(args.jobs) as pool:
            for status in pool.map(trial, jobs):
                print(status, flush=True)


if __name__ == "__main__":
    main()
