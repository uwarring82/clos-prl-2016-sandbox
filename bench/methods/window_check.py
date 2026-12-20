# SPDX-License-Identifier: MIT
"""Paired, coupled spectator check at the two largest flagged excursions.

OPENBLAS_NUM_THREADS=1 python -I bench/methods/window_check.py --workers 4
Use physical eta5 and either the reduced or original four active cutoffs.
Compare full mode 5 with its moving window on exactly the same samples.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from spectator_control import CUTS, phase_columns, read  # noqa: E402
from propagators import SpinModes  # noqa: E402


def trace(p, cuts, levels, n, columns, times):
    m = SpinModes(p["omega"], p["eta"], p["Om"], cuts + [levels])
    amplitudes = np.zeros((2, m.d, columns.shape[1]), complex)
    index, = np.flatnonzero(levels == n)
    amplitudes[0, index::len(levels)] = columns
    np.testing.assert_allclose(m.sz(amplitudes), 1., rtol=0, atol=1e-12)
    prev, values, drift = 0., [], 0.
    for t in times:
        amplitudes = m.step(amplitudes, t-prev)
        prev = t
        values.append(m.sz(amplitudes))
        norm2 = (abs(amplitudes)**2).sum(axis=(0, 1))
        drift = max(drift, float(abs(norm2-1).max()))
    return np.array(values), drift


def pair(job):
    p, cuts, c, window, n, columns, times = job
    full = np.arange(c+1)
    subset = np.arange(max(0, n-window), n+window+1)
    if subset[-1] > c:
        raise ValueError("the reference must contain the entire window")
    a, d1 = trace(p, cuts, full, n, columns, times)
    b, d2 = trace(p, cuts, subset, n, columns, times)
    return dict(n5=int(n), full=a.tolist(), window=b.tolist(), norm2_drift=max(d1, d2))


def paired(workers, original=False):
    data = read("n5.json")
    p = data["parameters"]
    ref = data["runs"]["typical_converged"]
    hybrid = data["runs"]["hybrid_spectator_mode5"]
    s, r = hybrid["S"], hybrid["R"]
    cuts = ref["cutoffs"][:4] if original else CUTS
    model = SpinModes(p["omega"][:4], p["eta"][:4], p["Om"], cuts)
    _, amplitudes, draws = phase_columns(model, p["nbar"], ref, hybrid)
    periods = [2.5, 6.3]
    times = np.array(periods) / p["Om"]
    c = ref["cutoffs"][-1]
    columns = np.hsplit(amplitudes * np.sqrt(s*r), s)
    jobs = [(p, cuts, c, hybrid["window"], n, x, times) for n, x in zip(draws, columns)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(pair, jobs))
    delta = np.array([np.subtract(row["full"], row["window"]) for row in rows])
    # Each occupation draw (with its R phases) is one independent cluster.
    means = delta.mean(axis=2)
    window_means = np.array([row["window"] for row in rows]).mean(axis=2)
    window_se = window_means.std(axis=0, ddof=1)/np.sqrt(s)
    if original:
        indices = [round(t*10) for t in periods]
        np.testing.assert_allclose(window_means.mean(axis=0), np.array(hybrid["sz"])[indices],
                                   rtol=0, atol=1e-9)
    return dict(active_cutoffs=cuts, window_se=window_se.tolist(),
                window_mean=window_means.mean(axis=0).tolist(), mode5_cutoff=c, half_window=hybrid["window"],
                eta5=p["eta"][-1], S=s, R=r, periods=periods, sign="full minus window",
                paired_mean=means.mean(axis=0).tolist(),
                paired_se=(means.std(axis=0, ddof=1)/np.sqrt(s)).tolist(),
                max_abs_single_column=np.max(abs(delta), axis=(0, 2)).tolist(),
                max_norm2_drift=max(row["norm2_drift"] for row in rows), rows=rows)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--original", action="store_true", help="use all PR active levels")
    print(json.dumps(paired(**vars(parser.parse_args())), indent=1, allow_nan=False))
