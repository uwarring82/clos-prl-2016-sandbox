# SPDX-License-Identifier: MIT
"""Recover the full random-phase columns behind the archived typicality traces.

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I bench/methods/replay_phases.py 5 OUT.json --workers 8
The number of workers only controls scheduling. No trajectories are discarded.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from propagators import SpinModes, _uniform, thermal_weights  # noqa: E402

GRID = 30
ORIGINAL_SEED = 7


class RealFactors(SpinModes):
    """Same real displacement product, acting on real and imaginary parts together."""
    def _kron(self, x, transpose):
        v = np.ascontiguousarray(x).view(np.float64)
        width = v.shape[-1]
        trailing = self.d * width
        for q, factor in zip(self.q, self.D):
            trailing //= q
            mat = factor.T if transpose else factor
            v = mat @ v.reshape(-1, q, trailing)
        return v.reshape(self.d, width).view(np.complex128)


def replay(model, nbar, times, total, columns, seed):
    """Slice the original SplitMix grid *after* encoding the full ensemble stride."""
    key = np.zeros(model.q, dtype=np.uint64)
    for indices in np.ogrid[tuple(slice(q) for q in model.q)]:
        key = key * np.uint64(GRID) + indices.astype(np.uint64)
    phases = _uniform(key.reshape(-1, 1) * np.uint64(total) +
                      np.asarray(columns, dtype=np.uint64), seed)
    p = thermal_weights(nbar, model.levels)
    x = np.zeros((2, model.d, len(columns)), dtype=complex)
    x[0] = np.sqrt(p)[:, None] * np.exp(2j * np.pi * phases)
    trace = []
    drift = 0.0
    prev = 0.0
    for t in times:
        if t != prev:
            x = model.step(x, t - prev)
            prev = t
        populations = (np.abs(x) ** 2).sum(axis=1)
        drift = max(drift, float(abs(populations.sum(axis=0) - 1).max()))
        trace.append(populations[0] - populations[1])
    return np.array(trace), drift


def batch(args):
    record, columns, seed = args
    params = record["parameters"]
    ref = record["runs"]["typical_converged"]
    model = RealFactors(params["omega"], params["eta"], params["Om"], ref["cutoffs"])
    times = np.asarray(record["periods"]) / params["Om"]
    samples, drift = replay(model, params["nbar"], times, ref["R"], columns, seed)
    if model.matvecs != ref["matvecs"] or drift > 1e-8 or not np.isfinite(samples).all():
        raise ValueError("Check propagator and norm")
    return samples, drift


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ions", type=int, choices=[4, 5])
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--seed", type=int, default=ORIGINAL_SEED)
    args = parser.parse_args()
    start = time.perf_counter()
    source = HERE / "results" / f"n{args.ions}.json"
    record = json.loads(source.read_text())
    ref = record["runs"]["typical_converged"]
    total = ref["R"]
    size = 1 if args.ions == 5 else 4
    tasks = [(record, list(range(i, min(i + size, total))), args.seed)
             for i in range(0, total, size)]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for response in pool.map(batch, tasks):
            results.append(response)
            print(f"{len(results)}/{len(tasks)} batches, {time.perf_counter()-start:.1f} s",
                  flush=True)
    y = np.column_stack([r[0] for r in results])
    if args.seed == ORIGINAL_SEED:
        np.testing.assert_allclose(y.mean(1), ref["sz"], rtol=0, atol=1e-10)
        np.testing.assert_allclose(y.std(1, ddof=1) / np.sqrt(total), ref["se"], rtol=0, atol=1e-10)
    out = dict(ions=args.ions, source_sha256=sha256(source.read_bytes()).hexdigest(),
               seed=args.seed, grid=[GRID] * args.ions, R=total, cutoffs=ref["cutoffs"],
               periods=record["periods"], sz_time_by_column=y.tolist(),
               max_norm2_drift=max(r[1] for r in results), workers=args.workers,
               seconds=time.perf_counter() - start, python=platform.python_version(),
               numpy=np.__version__, scipy=scipy.__version__)
    args.out.write_text(json.dumps(out, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
