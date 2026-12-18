"""python run_clos.py params.json; relative paths use the JSON directory."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from clos_ed import evolve, _thermal_weights
from clos_mf import evolve_mf


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("params", type=Path)
    args = parser.parse_args()
    raw = args.params.read_bytes()
    p = json.loads(raw)
    base = args.params.resolve().parent
    spec = p.get("times", p.get("fig3_window"))
    if isinstance(spec, dict):
        start, stop, num = spec["start"], spec["stop"], spec["num"]
        units = spec.get("units", "us")
    elif isinstance(spec, list) and len(spec) == 3:
        start, stop, num = spec
        units = "us"
    else:
        raise ValueError("Supply times or fig3_window as {start, stop, num, units}")
    if not isinstance(num, int) or num < 1:
        raise ValueError("num must be a positive integer")
    times = np.linspace(start, stop, num)
    # Om is Omega/2pi in MHz (clos_ed convention): t_us = t_bare / Om.
    if units == "bare_rabi_periods":
        if p["Om"] <= 0:
            raise ValueError("Period conversion requires Om > 0")
        times /= p["Om"]
    elif units != "us":
        raise ValueError("units must be us or bare_rabi_periods")
    if not np.all(np.isfinite(times)) or np.any(np.diff(times) <= 0):
        raise ValueError("Runner requires finite, strictly increasing times")
    method = p.get("method", "mf")
    if method not in ("mf", "dense"):
        raise ValueError("method must be dense or mf")
    wz_list = np.asarray(p["wz_list"], dtype=float)
    if wz_list.ndim != 1 or not wz_list.size or not np.all(np.isfinite(wz_list)):
        raise ValueError("wz_list must be a nonempty finite list")
    reference = None
    if p.get("reference") is not None:
        reference = np.loadtxt(base / p["reference"], ndmin=2)
        if not reference.size or reference.shape[1] != 2 or not np.all(np.isfinite(reference)):
            raise ValueError("reference must contain two finite columns")
        if p["Om"] <= 0:
            raise ValueError("Reference conversion requires Om > 0")
        reference[:, 0] /= p["Om"]
        reference = reference[np.argsort(reference[:, 0])]
        if reference[0, 0] < times[0] or reference[-1, 0] > times[-1]:
            raise ValueError("Simulation window must cover all reference times")
    curves, columns, headers = [], [times], ["time_us"]
    fig, ax = plt.subplots()
    begin = time.perf_counter()
    for i, wz in enumerate(wz_list):
        kwargs = {key: p[key] for key in ("N", "nc", "w", "eta1", "Om", "nbar")}
        kwargs.update(wz=float(wz), times=times, weights=p.get("weights"))
        if method == "mf":
            sz, retained, se = evolve_mf(
                **kwargs, R=p.get("R", 20), seed=p.get("seed", 0),
                exact=p.get("exact", False), cutoff=p.get("cutoff", 1e-6),
                return_stderr=True)
        else:
            sz, retained = evolve(**kwargs)
            se = np.zeros_like(sz)
        curve = dict(wz=float(wz), sz=sz.tolist(), stderr=se.tolist(), retained=retained)
        if method == "mf" and p.get("exact", False):
            prob, _ = _thermal_weights(p["N"], p["nc"], p["nbar"])
            curve["omitted_probability"] = float(prob[prob <= p.get("cutoff", 1e-6)].sum())
        if reference is not None:
            residual = np.interp(reference[:, 0], times, sz) - reference[:, 1]
            curve["rms_difference"] = float(np.sqrt(np.mean(residual**2)))
        curves.append(curve)
        columns.extend([sz, se])
        headers.extend([f"sz_{i}", f"stderr_{i}"])
        ax.plot(times, sz, label=f"wz={wz:g}")
        ax.fill_between(times, sz - se, sz + se, alpha=0.2)
    if reference is not None:
        ax.plot(reference[:, 0], reference[:, 1], "k.", label="reference")
    ax.set(xlabel="Time (us)", ylabel="sigma_z")
    ax.legend()
    fig.tight_layout()
    out = base / p.get("outdir", "outdir")
    out.mkdir(parents=True, exist_ok=True)
    result = dict(parameters=p, method=method, R=p.get("R", 20), seed=p.get("seed", 0),
                  exact=p.get("exact", False), cutoff=p.get("cutoff", 1e-6),
                  times_us=times.tolist(), curves=curves,
                  versions=dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__),
                  parameter_sha256=hashlib.sha256(raw).hexdigest(),
                  elapsed_seconds=time.perf_counter() - begin)
    (out / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    np.savetxt(out / "sz.csv", np.column_stack(columns), delimiter=",",
               header=",".join(headers), comments="")
    fig.savefig(out / "sz.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
