# SPDX-License-Identifier: MIT
"""Reproduce an individual deterministic MPS run on a PR #20 grid.

OPENBLAS_NUM_THREADS=1 python -I bench/methods/run_mps.py 5 32 1 > run.json
"""
import argparse
from dataclasses import asdict
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from mps import evolve, thermal_local  # noqa: E402


def run(n, cap, substeps, small=False):
    path = HERE / "results" / f"n{n}.json"
    data = json.loads(path.read_text())
    name = "dense_paper_cutoff" if small else "typical_converged"
    ref = data["runs"][name]
    p = data["parameters"]
    cuts = [ref["nc"]] * n if small else ref["cutoffs"]
    start = time.perf_counter()
    local = thermal_local(p["nbar"], cuts)
    tol = 1e-12
    z, norm, stats = evolve(p["omega"], p["eta"], p["Om"], local,
                            np.array(data["periods"]) / p["Om"],
                            cap=cap, substeps=substeps, tol=tol)
    elapsed = time.perf_counter() - start
    delta = z - ref["sz"]
    peak = int(np.argmax(abs(delta)))
    return dict(N=n, source=path.name, source_sha256=sha256(path.read_bytes()).hexdigest(),
                reference=name, cutoffs=cuts, cap_per_spin=cap, substeps=substeps,
                tol=tol, seconds=elapsed, python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__,
                blas_threads=os.getenv("OPENBLAS_NUM_THREADS"),
                stats=asdict(stats), max_norm2_drift=float(abs(norm-1).max()),
                max_gap=float(abs(delta[peak])), peak_period=data["periods"][peak],
                rms_gap=float(np.mean(delta**2)**.5),
                rms_reference_se=None if small else float(np.mean(np.square(ref["se"]))**.5),
                sz=z.tolist(), norm2=norm.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=[4, 5])
    parser.add_argument("cap", type=int)
    parser.add_argument("substeps", type=int)
    parser.add_argument("--small", action="store_true", help="compare with saved dense ED")
    print(json.dumps(run(**vars(parser.parse_args())), allow_nan=False, indent=1))
