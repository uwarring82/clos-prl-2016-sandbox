# SPDX-License-Identifier: MIT
"""Dense ED and historical controls for the frozen one-ion spin benchmark."""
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
sys.path[:0] = [str(ROOT / "numerics"), str(ROOT / "experiments"), str(HERE.parent)]
import clos_ed
from fig2_archive import finite_trace, legacy_eta
from mapping_check import mapped

PLAN = "notes/2026-12-19-spin-benchmark-plan.md"
FROZEN = "494599efbd8c3a35e3d719e046c92b7ab1b538dc186ff454cedc493e69e5e3dc"
ARCHIVE = "numerics/params/ref/1ion_wz0_num_nc20.dat"
MEASURED = "numerics/params/ref/1ion_wz0_exp.dat"
INPUTS = (PLAN, ARCHIVE, MEASURED, "numerics/clos_ed.py",
          "experiments/fig2_archive.py", "bench/spin/mapping_check.py",
          "bench/spin/reference/stage0.py")
CASES = {"zero": 0.0, "plus": 0.7, "minus": -0.7}


def compute():
    start = time.perf_counter()
    pins = {k: sha256((ROOT / k).read_bytes()).hexdigest() for k in INPUTS}
    if pins[PLAN] != FROZEN:
        raise ValueError("Protocol differs from the frozen revision")
    ref = np.loadtxt(ROOT / ARCHIVE)
    data = np.loadtxt(ROOT / MEASURED)
    forward = data[:, 0] >= 0
    assert (ref.shape, data.shape, sum(forward)) == ((201, 2), (100, 3), 99)
    x = np.arange(131, dtype=float) / 10
    extra = np.r_[ref[:, 0], data[forward, 0]]
    nu, drive, eta, nb = 0.724, 0.73, 0.54, 0.8
    out = dict(x=x.tolist(), detuning_MHz=CASES, drive_MHz=drive,
               mode_MHz=nu, eta=eta, nbar=nb, bias_MHz=nu*eta**2,
               archive_x=ref[:, 0].tolist(), archive_z=ref[:, 1].tolist(),
               archive_rows=np.arange(len(ref)).tolist(),
               measured_x=data[forward, 0].tolist(), measured_z=data[forward, 1].tolist(),
               measured_error=data[forward, 2].tolist(), measured_rows=np.flatnonzero(forward).tolist(),
               prezero=data[~forward].tolist(), prezero_rows=np.flatnonzero(~forward).tolist(),
               row_base=0, input_sha256=pins, cutoffs=[22, 60], scored_cutoff=22,
               checks={}, high_cutoff={}, mapped_cutoff_60={})
    for key, det in CASES.items():
        grid = np.r_[x, extra] if key == "zero" else x
        times = grid / drive
        traces = {}
        for nc in (22, 60):
            traces[nc], _ = clos_ed.evolve(1, nc, [nu], eta, drive, det, nb, times)
        z = traces[22]
        out[key] = z[:len(x)].tolist()
        out["high_cutoff"][key] = traces[60][:len(x)].tolist()
        diff = abs(traces[60] - z)
        checks = {"max_cutoff_change": float(max(diff[:len(x)]))}
        if key == "zero":
            checks["max_cutoff_change_native"] = float(max(diff[len(x):]))
            out["archive_ed"], out["measured_ed"] = np.split(z[len(x):], [len(ref)])
        for sign in (-1, 1):
            y = mapped([nu], [eta], drive, [nb], 60, times[:len(x)], wz=det, sign=sign)
            checks[f"max_mapping_error_sign_{sign}"] = float(max(abs(y-traces[60][:len(x)])))
            if sign == -1:
                out["mapped_cutoff_60"][key] = y.tolist()
        out["checks"][key] = checks
    results = finite_trace(extra / 0.735, nu, 0.735, 0.75, legacy_eta(nu), 10)
    out["replay_archive"], out["replay_measured"] = np.split(results, [len(ref)])
    out["replay_parameters"] = dict(eta=legacy_eta(nu), nbar=0.75, drive_MHz=0.735,
                                    mode_MHz=nu, cutoff=10, finite=True)
    for k in ("archive_ed", "measured_ed", "replay_archive", "replay_measured"):
        out[k] = out[k].tolist()
    out["runtime"] = dict(seconds=time.perf_counter()-start,
                          peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                          python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                          blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"), arch=platform.machine())
    return out


if __name__ == "__main__":
    print(json.dumps(compute(), indent=1, allow_nan=False))
