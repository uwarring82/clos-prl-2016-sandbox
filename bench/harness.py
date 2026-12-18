"""Usage: python bench/harness.py --N 1 2 --nc 6 8 10
    --methods dense mf_exact mf_sampled --out-json bench/results.jsonl
    --out-md bench/results.md [--nmax-dim 20000] [--timeout 600]

Dense is always attempted and reported once per pair, even when it is
requested only implicitly as a reference. Output directories must exist.
"""

import argparse
from contextlib import redirect_stdout
from datetime import UTC, datetime
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

sys.dont_write_bytecode = True

import numpy as np
import scipy

SCRIPT = Path(__file__).resolve()
ROOT = SCRIPT.parents[1]
METHODS = ("dense", "mf_exact", "mf_sampled")


def method_args(method):
    if method == "dense":
        return {}
    return dict(R=20, seed=0, cutoff=1e-6, exact=method == "mf_exact")


def worker(N, nc, method):
    import resource

    sys.path.insert(0, str(ROOT / "numerics"))
    with redirect_stdout(sys.stderr):
        from chain import modes

        if method == "dense":
            from clos_ed import evolve
        else:
            from clos_mf import evolve_mf as evolve

        w_ratio, b = modes(N, center=0)
        Om = 0.73
        times = np.linspace(0, 14.7 / Om, 201)
        args = (N, nc, 0.724 * w_ratio, 0.54, Om, 0.0, 0.8, times)
        kwargs = dict(weights=b, **method_args(method))
        start = perf_counter()
        sz, retained = evolve(*args, **kwargs)
        wall_s = perf_counter() - start

    sz = np.asarray(sz, dtype=float)
    if sz.shape != times.shape or not np.isfinite(sz).all():
        raise ValueError("evolve returned an invalid sz trace")
    trace = sz.tolist()
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    peak_mib = rss / (1024**2 if sys.platform == "darwin" else 1024)
    print(json.dumps(dict(sz=trace, retained=float(retained), wall_s=wall_s,
                          peak_mib=peak_mib), allow_nan=False))


def run_case(N, nc, method, dim, opts):
    result = dict(status="ok", retained=None, wall_s=None, peak_mib=None)
    if method == "dense" and dim > opts.nmax_dim:
        result["status"] = "skipped_dim"
        return result, None

    cmd = [sys.executable, "-B", str(SCRIPT), "--worker", str(N), str(nc), method]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              errors="replace", check=True, timeout=opts.timeout)
        payload = json.loads(proc.stdout)
        trace = np.asarray(payload.pop("sz"), dtype=float)
        result.update(payload)
        return result, trace
    except subprocess.TimeoutExpired:
        result["status"] = "timeout"
    except subprocess.CalledProcessError as exc:
        result.update(status="error", detail=(exc.stderr.strip() or str(exc))[-2000:])
    except (OSError, ValueError, KeyError) as exc:
        result.update(status="error", detail=str(exc))
    return result, None


def provenance():
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"], cwd=ROOT,
            text=True, stderr=subprocess.DEVNULL, timeout=5,
        ).strip() or "nogit"
    except (OSError, subprocess.SubprocessError):
        commit = "nogit"
    return dict(commit=commit, python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__,
                machine=platform.machine(), system=platform.system(),
                cpu_count=os.cpu_count())


def write_markdown(source, target):
    columns = ("N", "nc", "dim", "method", "wall_s", "peak_MiB",
               "max_abs_err", "status", "commit", "date")
    keys = ("N", "nc", "dim", "method", "wall_s", "peak_mib",
            "max_abs_err", "status", "commit")

    def line(values):
        cells = ("—" if v is None else f"{v:.6g}" if isinstance(v, float)
                 else str(v) for v in values)
        return "| " + " | ".join(cells) + " |\n"

    with source.open(encoding="utf-8") as src, target.open("w", encoding="utf-8") as dst:
        dst.write(line(columns))
        dst.write(line(["---"] * len(columns)))
        for raw in src:
            if raw.strip():
                row = json.loads(raw)
                dst.write(line([row.get(key) for key in keys]
                               + [row["timestamp"][:10]]))


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[1])
    parser.add_argument("--N", type=int, nargs="+", required=True)
    parser.add_argument("--nc", type=int, nargs="+", required=True)
    parser.add_argument("--methods", choices=METHODS, nargs="+", required=True)
    parser.add_argument("--out-json", type=Path, required=True)
    parser.add_argument("--out-md", type=Path, required=True)
    parser.add_argument("--nmax-dim", type=int, default=20000)
    parser.add_argument("--timeout", type=float, default=600)
    opts = parser.parse_args()
    if min(opts.N) < 1 or min(opts.nc) < 0 or opts.nmax_dim < 0:
        parser.error("N must be positive; nc and nmax-dim must be nonnegative")
    if not math.isfinite(opts.timeout) or opts.timeout <= 0:
        parser.error("timeout must be finite and positive")
    if opts.out_json.resolve() == opts.out_md.resolve():
        parser.error("output paths must be distinct")
    return opts


def benchmark_pair(N, nc, methods, opts, info, out):
    dim = 2 * (nc + 1)**N
    reference = None
    reference_status = None
    for method in methods:
        timestamp = datetime.now(UTC).isoformat(timespec="seconds")
        result, trace = run_case(N, nc, method, dim, opts)
        if method == "dense":
            reference, reference_status = trace, result["status"]
        error = None
        if trace is not None and reference is not None:
            error = float(np.max(np.abs(trace - reference)))
        row = dict(info, N=N, nc=nc, dim=dim, method=method,
                   timestamp=timestamp, method_args=method_args(method),
                   max_abs_err=error, reference_status=reference_status, **result)
        out.write(json.dumps(row, allow_nan=False) + "\n")
        out.flush()
        print(f"N={N} nc={nc} dim={dim} {method}: {result['status']}", flush=True)


def main():
    opts = parse_args()
    info = provenance()
    methods = tuple(dict.fromkeys(("dense", *opts.methods)))
    with opts.out_json.open("a", encoding="utf-8") as out:
        for N in dict.fromkeys(opts.N):
            for nc in dict.fromkeys(opts.nc):
                benchmark_pair(N, nc, methods, opts, info, out)
    write_markdown(opts.out_json, opts.out_md)


if __name__ == "__main__":
    if len(sys.argv) == 5 and sys.argv[1] == "--worker":
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    else:
        main()
