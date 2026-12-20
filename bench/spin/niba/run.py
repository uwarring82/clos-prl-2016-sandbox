# SPDX-License-Identifier: MIT
"""One-ion stage 0, static NIBA. Replay with python -I run.py OUTPUT_DIRECTORY."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

# Set before importing the numerical stack, also in each isolated worker.
THREADS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
for variable in THREADS:
    os.environ[variable] = "1"

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PLAN = ROOT / "notes" / "2026-12-19-spin-benchmark-plan.md"
REFERENCE = HERE.parent / "reference" / "stage0.json"
DETUNINGS = {"zero": 0.0, "plus": 0.7, "minus": -0.7}
NATIVE = ("archive", "measured")
DRIVE, MODE, ETA, NBAR = 0.73, 0.724, 0.54, 0.8
TAU = 2 * np.pi


def kernels(u, delta, eta=ETA):
    """Lag in bare periods. The up-to-down kernel is (s+a)/2."""
    v = TAU * MODE / DRIVE * u
    b = TAU * delta / DRIVE * u
    phase = eta**2 * np.sin(v)
    envelope = TAU**2 * np.exp(-2 * eta**2 * (2 * NBAR + 1) * np.sin(v / 2)**2)
    return (envelope * np.cos(phase) * np.cos(b),
            envelope * np.sin(phase) * np.sin(b))


def solve(stop, delta, steps, nodes, eta=ETA):
    """Integrate the full-memory Volterra equation on x = 0, h, ..., stop."""
    h = 1.0 / steps
    m = int(round(steps * stop))
    x = np.arange(m + 1) / steps
    if x[-1] != stop:
        raise ValueError("The final point must lie on the evolution grid")
    q, weights = np.polynomial.legendre.leggauss(nodes)
    lags = x[:-1, None] + (q + 1) * (h / 2)
    # The kernel primitives vanish at zero. Advance each over all panels.
    a, b = [np.r_[0.0, np.cumsum(k @ (weights * (h / 2)))]
            for k in kernels(lags, delta, eta)]
    # Trapezoidal convolution. Fold z(0)=1 and the integrated source into rhs.
    rhs = 1 - (h / 2) * (a[1:] + np.cumsum(b[:-1] + b[1:]))
    rev = a[::-1].copy()
    z = np.empty_like(x)
    z[0] = 1.0
    for n in range(1, m + 1):
        z[n] = rhs[n - 1] - h * (rev[-n:-1] @ z[1:n])
    return x, z


def sample(x, z, targets):
    """Bracket all targets, including the terminal point, with no extrapolation."""
    t = np.asarray(targets)
    if not np.all((0 <= t) & (t <= x[-1])):
        raise ValueError("Reference times outside the forward evolution window")
    return np.interp(t, x, z).tolist()


def read_grid():
    ref = json.loads(REFERENCE.read_text())
    if (ref["detuning_MHz"] != DETUNINGS or
            (ref["drive_MHz"], ref["mode_MHz"], ref["eta"], ref["nbar"]) !=
            (DRIVE, MODE, ETA, NBAR)):
        raise ValueError("Stage-0 parameters changed")
    for key in ("x", "archive_x", "measured_x"):
        grid = np.asarray(ref[key])
        if not (np.all(np.diff(grid) > 0) and grid[0] >= 0):
            raise ValueError(f"Bad time grid in {key}")
    return ref


def record(steps, nodes):
    if sys.platform != "linux":
        raise RuntimeError("The memory record uses Linux ru_maxrss in KiB")
    ref = read_grid()
    inputs = (Path(__file__).resolve(), HERE / "protocol.md", PLAN, REFERENCE)
    hashes = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in inputs}
    traces, elapsed = {}, {}
    for key, delta in DETUNINGS.items():
        t0 = time.perf_counter()
        x, z = solve(14.7 if key == "zero" else 13.0, delta, steps, nodes)
        traces[key] = sample(x, z, ref["x"])
        if key == "zero":
            for grid in NATIVE:
                traces[grid] = sample(x, z, ref[grid + "_x"])
        elapsed[key] = time.perf_counter() - t0
    cpu = next((line.split(":", 1)[1].strip()
                for line in Path("/proc/cpuinfo").read_text().splitlines()
                if line.startswith("model name")), platform.machine())
    return dict(method="static NIBA", stage=0, plan_revision="5a9f6bdc8c2f",
                input_sha256=hashes, N=1, mode_MHz=MODE, drive_MHz=DRIVE, nbar=NBAR,
                eta=ETA, detuning_MHz=DETUNINGS, initial_z=1.0,
                steps_per_period=steps, gauss_nodes_per_panel=nodes,
                kernel_history="full", zero_stop_periods=14.7, signed_stop_periods=13.0,
                seconds=elapsed, peak_MiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
                platform=dict(cpu=cpu, system=platform.system(), python=platform.python_version(),
                              numpy=np.__version__, processes=1, blas_threads=1),
                traces=traces)


def distances(lhs, rhs):
    return {k: float(np.max(np.abs(np.subtract(v, rhs[k])))) for k, v in lhs.items()}


def save(path, data):
    path.write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


def sweep(out):
    """Use one fresh Linux worker per (steps, nodes) pair."""
    out.mkdir(parents=True, exist_ok=False)

    def evaluate(steps, nodes):
        name = f"n{steps}_q{nodes}.json"
        data = json.loads(subprocess.check_output(
            [sys.executable, "-I", str(Path(__file__).resolve()),
             "--worker", str(steps), str(nodes)], text=True))
        save(out / name, data)
        return data["traces"]

    changes = {}
    previous = evaluate(500, 4)
    for steps in (1000, 2000, 4000, 8000):
        fine = evaluate(steps, 4)
        delta_t = distances(fine, previous)
        changes[f"steps_{steps//2}_to_{steps}_q4"] = delta_t
        if steps >= 2000 and max(delta_t.values()) <= 0.001:
            break
        previous = fine
    previous = evaluate(steps, 1)
    for nodes in (2, 4, 8):
        result = fine if nodes == 4 else evaluate(steps, nodes)
        delta_q = distances(result, previous)
        changes[f"nodes_{nodes//2}_to_{nodes}_n{steps}"] = delta_q
        if nodes >= 4 and max(delta_q.values()) <= 0.001:
            break
        previous = result
    if nodes == 8:
        # Keep the final time-step check at fixed final quadrature as well.
        delta_t = distances(result, evaluate(steps // 2, 8))
        changes[f"steps_{steps//2}_to_{steps}_q8"] = delta_t
    self_converged = max(*delta_t.values(), *delta_q.values()) <= 0.001
    save(out / "trace.json", result)
    ref = read_grid()
    checks = {}
    for key in DETUNINGS:
        diff = np.subtract(result[key], ref[key])
        peak = int(np.argmax(abs(diff)))
        checks[key] = dict(max_abs=float(abs(diff[peak])), period=ref["x"][peak],
                           rms=float(np.mean(diff**2)**0.5),
                           reference_change=ref["checks"][key]["max_cutoff_change"])
    passed = self_converged and max(c["max_abs"] for c in checks.values()) <= 0.003
    report = dict(final_run=f"n{steps}_q{nodes}.json", max_change=changes,
                  self_converged=self_converged, common_grid_vs_ED=checks, passed=passed)
    save(out / "summary.json", report)
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--worker":
        print(json.dumps(record(int(sys.argv[2]), int(sys.argv[3])), allow_nan=False))
    elif len(sys.argv) == 2:
        sweep(Path(sys.argv[1]))
    else:
        raise SystemExit(__doc__)
