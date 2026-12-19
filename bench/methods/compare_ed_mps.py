# SPDX-License-Identifier: MIT
"""Replay one Linux Fig. 2(a) timing in a fresh process. See the ED/MPS note."""
import argparse
import json
import os
from pathlib import Path
import resource
import sys
import time

HERE = Path(__file__).resolve().parent


def measure(n, kind):
    if not sys.platform.startswith("linux"):
        raise SystemExit("The peak RSS conversion assumes Linux.")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"

    import numpy as np

    sys.path.insert(0, str(HERE))
    from run import dense
    from run_mps import run

    doc = json.loads((HERE / "results" / f"n{n}.json").read_text())
    ref = doc["runs"]["dense_paper_cutoff"]
    times = np.array(doc["periods"]) / doc["parameters"]["Om"]
    start = time.perf_counter()
    if kind == "dense":
        z, _, solver_s = dense(n, ref["nc"], times)
    else:
        result = run(n, 40, 1, small=True)
        z = np.array(result["sz"])
        solver_s = result["seconds"]
    elapsed = time.perf_counter() - start
    err = z - ref["sz"]
    return dict(n=n, kind=kind, dim=ref["dim"], samples=len(z),
                time_s=elapsed, solver_s=solver_s,
                rss_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                max_diff=float(abs(err).max()),
                rms_diff=float((err @ err / len(err)) ** 0.5))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=[4, 5])
    parser.add_argument("kind", choices=["mps", "dense"])
    print(json.dumps(measure(**vars(parser.parse_args())), allow_nan=False))
