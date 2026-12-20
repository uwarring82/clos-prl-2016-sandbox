# SPDX-License-Identifier: MIT
"""Two-stage diagonalisation. Only the second pass evaluates spin fluctuations."""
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
sys.path.insert(0, str(ROOT / "experiments/fig4time"))
import fig4_ed as ed

CUTS = {2: (16, 22), 3: (11, 12)}
TOL = 1e-10
SUFFIXES = (("", TOL), ("_fine", TOL / 10), ("_coarse", TOL * 10))


def detuning(n, j):
    if n not in CUTS or j not in range(10):
        raise ValueError("outside the frozen grid")
    return ((53 + 100*j) if n == 2 else (63 + 120*j)) / 1000


def weights(nbar, nc, support):
    """Raw product probabilities with a possibly smaller preparation box."""
    if not 0 <= support <= nc:
        raise ValueError("thermal support outside dynamics box")
    k = np.arange(nc + 1)
    w = np.ones(1)
    for mean in nbar:
        p = (mean / (1 + mean)) ** k / (1 + mean)
        p[k > support] = 0
        w = np.kron(w, p)
    return w


def dimensions(energy, up, w, drive):
    """Features only. No spin operator, spin trace or transition-gap calculation."""
    prob = up**2
    rho2 = (up.T @ (w[:, None] * up))**2
    comp, mix = ed._window_dimensions(energy, prob, rho2, w, 12 / drive)
    limit = {}
    for suffix, tol in SUFFIXES:
        starts = np.r_[0, np.flatnonzero(np.diff(energy) > tol) + 1]
        if len(starts) == len(energy):
            p, q = prob, rho2.trace()
        else:
            p = np.add.reduceat(prob, starts, axis=1)
            q = ed._collapse(rho2, starts).trace()
        limit["energy_groups" + suffix] = len(starts)
        limit["component" + suffix] = float(w @ (1 / np.einsum("ij,ij->i", p, p)))
        limit["mixed" + suffix] = float(1 / q)
    return {"inf": limit, "12": dict(component=comp, mixed=mix)}


def targets(energy, up, w, drive):
    """Recompute both dimensions alongside the spin SD, returning raw quantities.

    The archived routine checks a unit trace. Its inputs are normalised only
    internally and all mass factors are restored before output.
    """
    mass = float(w.sum())
    r = ed.observables(energy, up, w / mass, drive, (12,), (20, 40), 1., TOL)
    window, = r["windows"]
    finite = dict(component=mass * window["d_component"], mixed=window["d_mixed"] / mass**2,
                  sd=mass * window["sd"]["20"], sd40=mass * window["sd"]["40"])
    limit = {}
    for suffix, _ in SUFFIXES:
        for field in ("energy_groups", "gap_groups"):
            limit[field + suffix] = r[field + suffix]
        limit["component" + suffix] = mass * r["d_component_inf" + suffix]
        limit["mixed" + suffix] = r["d_mixed_inf" + suffix] / mass**2
        limit["sd" + suffix] = mass * r["sd_inf" + suffix]
    return {"inf": limit, "12": finite, "trace": [mass * z for z in r["trace"]]}


def solve(n, j, evaluate):
    axial, drive, nb = ed.TABLE3[n]
    ratio, b = ed.modes(n)
    omega = axial * ratio
    eta = .54 * b * np.sqrt(omega[0] / omega)
    det = detuning(n, j)
    low, high = CUTS[n]
    boxes = {}
    for nc, cases in ((low, (("low", low),)), (high, (("bridge", low), ("high", high)))):
        h = ed.hamiltonian(nc, omega, eta, drive, det)
        energy, v = ed.eigh(h, overwrite_a=True, driver="evd")
        up = np.ascontiguousarray(v[:len(energy)//2])
        del h, v
        for label, support in cases:
            w = weights(nb, nc, support)
            boxes[label] = dict(nc=nc, support=support, nbar=list(nb), dimension=len(energy),
                                mass=float(w.sum()), initial_purity=float(w @ w),
                                **evaluate(energy, up, w, drive))
        del up
    return dict(n=n, j=j, detuning_MHz=det, omega_MHz=omega.tolist(), eta=eta.tolist(),
                drive_MHz=drive, tol_MHz=TOL, boxes=boxes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("features", "targets"))
    parser.add_argument("outdir", type=Path)
    parser.add_argument("n", type=int, choices=CUTS)
    parser.add_argument("j", type=int, choices=range(10))
    args = parser.parse_args()
    notes = ["2026-12-20-mix-plan"]
    if args.stage == "targets":
        notes.append("2026-12-20-mix-lock")
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", *notes], check=True)
    hashes = {s: sha256((ROOT / "notes" / (s + ".md")).read_bytes()).hexdigest() for s in notes}
    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / f"{args.stage[0]}{args.n}_{args.j}.json"
    if path.exists():
        raise FileExistsError(path)
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    started, then = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    result = solve(args.n, args.j, dimensions if args.stage == "features" else targets)
    elapsed = time.perf_counter() - then
    record = dict(stage=args.stage, revision=revision, note_sha256=hashes,
                  started_utc=started, elapsed_s=elapsed, python=platform.python_version(),
                  machine=platform.machine(), system=platform.system(), numpy=np.__version__,
                  scipy=scipy.__version__, threads={k: os.environ.get(k) for k in
                  ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")}, **result)
    data = json.dumps(record, indent=1, allow_nan=False) + "\n"
    with path.open("x", encoding="utf-8") as f:
        f.write(data)
    print(path.name, sha256(path.read_bytes()).hexdigest(), f"{elapsed:.2f} s")


if __name__ == "__main__":
    main()
