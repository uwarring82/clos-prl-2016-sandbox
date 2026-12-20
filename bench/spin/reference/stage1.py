# SPDX-License-Identifier: MIT
"""Fixed-grid ED at both cutoffs. With two ions also check the exact signed map."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import resource
import sys
import time
import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT/"numerics"), str(HERE.parent), str(ROOT/"bench/methods")]
from chain import modes
from clos_ed import evolve
from mapping_check import mapped
from propagators import TABLE3


def compute(n):
    files = ("notes/2026-12-19-spin-benchmark-plan.md", "numerics/clos_ed.py",
             "numerics/chain.py", "bench/methods/propagators.py",
             "bench/spin/mapping_check.py", "bench/spin/reference/stage1.py")
    pins = {k: sha256((ROOT/k).read_bytes()).hexdigest() for k in files}
    t0 = time.perf_counter()
    nu, drive, nb = TABLE3[n]
    ratios, b = modes(n)
    omega = nu*ratios
    eta = 0.54*b*np.sqrt(omega[0]/omega)
    x = np.arange(131, dtype=float)/10
    cutoffs = (16,22) if n == 2 else (13,14)
    det = {"zero":0., "plus":0.7, "minus":-0.7} if n == 2 else {"zero":0.}
    out = dict(N=n, x=x.tolist(), cutoffs=cutoffs, detuning_MHz=det,
               omega_MHz=omega.tolist(), eta=eta.tolist(), b=b.tolist(),
               drive_MHz=drive, nbar=nb, bias_MHz=float(omega@(eta**2)),
               input_sha256=pins, low={}, checks={}, mapped={})
    for key, delta in det.items():
        obs, timings, w = [], [], []
        for nc in cutoffs:
            tick = time.perf_counter()
            sz, weight = evolve(n,nc,omega,0.54,drive,delta,nb,x/drive,weights=b)
            timings.append(time.perf_counter()-tick)
            w.append(weight)
            obs.append(sz)
            print(n, key, nc, timings[-1], "s", file=sys.stderr, flush=True)
        out["low"][key], out[key] = (y.tolist() for y in obs)
        diff = abs(obs[1]-obs[0])
        checks = dict(max_cutoff_change=float(diff.max()), peak_x=float(x[diff.argmax()]),
                      seconds=timings, retained=w)
        if n == 2:
            tick = time.perf_counter()
            y = mapped(omega,eta,drive,nb,cutoffs[-1],x/drive,wz=delta,sign=-1)
            out["mapped"][key] = y.tolist()
            checks["max_mapping_change"] = float(max(abs(y-obs[-1])))
            checks["mapping_s"] = time.perf_counter()-tick
        out["checks"][key] = checks
    out["runtime"] = dict(seconds=time.perf_counter()-t0, arch=platform.machine(),
                          peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                          python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                          blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=[2,3])
    print(json.dumps(compute(p.parse_args().n), indent=1, allow_nan=False))
