# SPDX-License-Identifier: MIT
"""Changed thermal preparations in two passes.

The feature pass evaluates the raw mixed purity Q alone. It builds no spin
operator, spin trace or transition-gap sum. The target pass runs only after
the prediction lock and re-evaluates Q beside the spin SD.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "experiments/fig4fresh"), str(Path(__file__).resolve().parent)]
import compute as fresh
from compute import ed
from forecast import ARMS, OUT, TIMES

RUNS = OUT / "runs"
NOTES = {"features": ["2026-12-20-prep-plan"],
         "targets": ["2026-12-20-prep-plan", "2026-12-20-prep-lock"]}


def arms(n):
    return {arm: means for arm, (count, means) in ARMS.items() if count == n}


def mixed_q(energy, up, w, drive):
    """Raw purity of the time-averaged mixture, all cross terms included."""
    rho2 = (up.T @ (w[:, None] * up))**2
    finite = 0.
    for i in range(0, len(energy), 512):
        span = slice(i, i + 512)
        kernel = np.sinc((energy[span, None] - energy) * (12 / drive))
        finite += np.einsum("ij,ij->", rho2[span], kernel**2)
    out = {"12": float(finite)}
    for suffix, tol in fresh.SUFFIXES:
        starts = np.r_[0, np.flatnonzero(np.diff(energy) > tol) + 1]
        q = rho2.trace() if len(starts) == len(energy) else ed._collapse(rho2, starts).trace()
        out["inf" + suffix] = float(q)
        out["energy_groups" + suffix] = len(starts)
    return out


def box(nbar, nc, support, w, values):
    return dict(nc=nc, support=support, nbar=list(nbar), mass=float(w.sum()),
                initial_purity=float(w @ w), **values)


def spectrum(n, nc, det):
    axial, drive, _ = ed.TABLE3[n]
    ratio, b = ed.modes(n)
    omega = axial * ratio
    eta = .54 * b * np.sqrt(omega[0] / omega)
    h = ed.hamiltonian(nc, omega, eta, drive, det)
    energy, v = ed.eigh(h, overwrite_a=True, driver="evd")
    up = np.ascontiguousarray(v[:len(energy)//2])
    return energy, up, drive, omega, eta


def features(n, j):
    """High boxes only. One diagonalisation serves every preparation."""
    det = fresh.detuning(n, j)
    high = fresh.CUTS[n][1]
    energy, up, drive, omega, eta = spectrum(n, high, det)
    result = {}
    for arm, means in arms(n).items():
        w = fresh.weights(means, high, high)
        result[arm] = box(means, high, high, w, mixed_q(energy, up, w, drive))
    return dict(n=n, j=j, kHz=round(1000*det), dimension=len(energy), drive_MHz=drive,
                omega_MHz=omega.tolist(), eta=eta.tolist(), arms=result)


def targets(n, j):
    """Spin SD with Q re-evaluated, on the low, embedded and high supports."""
    det = fresh.detuning(n, j)
    low, high = fresh.CUTS[n]
    result = {arm: {} for arm in arms(n)}
    for nc, cases in ((low, (("low", low),)), (high, (("bridge", low), ("high", high)))):
        energy, up, drive, omega, eta = spectrum(n, nc, det)
        for arm, means in arms(n).items():
            for label, support in cases:
                w = fresh.weights(means, nc, support)
                values = fresh.targets(energy, up, w, drive)
                if label != "high":
                    del values["trace"]
                result[arm][label] = box(means, nc, support, w, values)
        del energy, up
    return dict(n=n, j=j, kHz=round(1000*det), drive_MHz=drive, tol_MHz=fresh.TOL,
                omega_MHz=omega.tolist(), eta=eta.tolist(), arms=result)


def run(stage, n, j):
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", *NOTES[stage]], check=True)
    hashes = {s: sha256((ROOT / "notes" / (s + ".md")).read_bytes()).hexdigest() for s in NOTES[stage]}
    RUNS.mkdir(parents=True, exist_ok=True)
    path = RUNS / f"{stage[0]}{n}_{j}.json"
    if path.exists():
        raise FileExistsError(path)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    started, then = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    result = (features if stage == "features" else targets)(n, j)
    record = dict(stage=stage, revision=revision, note_sha256=hashes, started_utc=started,
                  elapsed_s=time.perf_counter() - then, python=platform.python_version(),
                  machine=platform.machine(), system=platform.system(), numpy=np.__version__,
                  scipy=scipy.__version__, threads={k: os.environ.get(k) for k in
                  ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")}, **result)
    with path.open("x", encoding="utf-8") as f:
        f.write(json.dumps(record, indent=1, allow_nan=False) + "\n")
    print(path.name, sha256(path.read_bytes()).hexdigest(), f"{record['elapsed_s']:.2f} s")


def table(stage):
    """Assemble the four-field table read by score.py, in the frozen row order."""
    frozen = json.loads((OUT / "frozen.json").read_bytes())
    rows = []
    for f in frozen["forecasts"]:
        n = ARMS[f["arm"]][0]
        j, = [j for j in range(10) if round(1000*fresh.detuning(n, j)) == f["kHz"]]
        r = json.loads((RUNS / f"{stage[0]}{n}_{j}.json").read_bytes())
        if (r["stage"], r["n"], r["j"], r["kHz"]) != (stage, n, j, f["kHz"]):
            raise ValueError("Record mismatch")
        a = r["arms"][f["arm"]]
        if stage == "features":
            values = {"inf": a["inf"], "12": a["12"]}
        else:
            values = {"inf": a["high"]["inf"]["sd"], "12": a["high"]["12"]["sd"]}
        rows.append(dict(arm=f["arm"], kHz=f["kHz"], **values))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("features", "targets"):
        p = sub.add_parser(name)
        p.add_argument("n", type=int, choices=fresh.CUTS)
        p.add_argument("j", type=int, choices=range(10))
    sub.add_parser("table").add_argument("stage", choices=("features", "targets"))
    args = parser.parse_args()
    if args.command == "table":
        print(json.dumps(table(args.stage), indent=1, allow_nan=False))
    else:
        run(args.command, args.n, args.j)


if __name__ == "__main__":
    main()
