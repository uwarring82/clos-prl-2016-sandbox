# SPDX-License-Identifier: MIT
"""Prospective relaxation study. One run per ion count and detuning, after the freeze."""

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
sys.path[:0] = [str(Path(__file__).resolve().parent), str(ROOT / "experiments/fig4fresh")]
from reference import RATES, stationary
from compute import ed, weights

NOTE = "2026-12-20-relax-plan"
CUTS = {1: (20, 30), 2: (16, 22), 3: (11, 12), 4: (5, 6)}
KHZ = (57, 257, 457, 657, 857)
TOLS = {"central": 1e-10, "fine": 1e-11, "coarse": 1e-9}


def limits(e, coeff, rho2, drive):
    """Merge energy blocks, then positive gaps, before constructing line powers."""
    out = {}
    lines = None
    for name, tol in TOLS.items():
        starts = np.r_[0, np.flatnonzero(np.diff(e) > tol) + 1]
        if len(starts) == len(e):
            if lines is None:
                lines = ed._sorted_lines(e, coeff)
            gaps, amps = lines
            mean, q = coeff.trace(), rho2.trace()
        else:
            c = ed._collapse(coeff, starts)
            levels = np.add.reduceat(e, starts) / np.diff(np.r_[starts, len(e)])
            gaps, amps = ed._sorted_lines(levels, c)
            mean, q = c.trace(), ed._collapse(rho2, starts).trace()
        if not len(gaps):
            raise ValueError("No nonzero energy gap")
        first = np.r_[0, np.flatnonzero(np.diff(gaps) > tol) + 1]
        g = np.add.reduceat(gaps, first) / np.diff(np.r_[first, len(gaps)])
        a = np.add.reduceat(amps, first)
        out[name] = dict(
            levels=len(starts),
            gaps=len(first),
            mean=float(mean),
            sd=float(np.sqrt(2 * (a @ a))),
            Q=float(q),
            var4={str(r): stationary(g, a, drive, r) for r in RATES},
        )
        del first, g, a
    return out


def evaluate(e, up, w, drive):
    rho = up.T @ (w[:, None] * up)
    c = 2 * (up.T @ up)
    c.flat[:: len(e) + 1] -= 1
    c *= rho
    c = 0.5 * (c + c.T)
    np.square(rho, out=rho)
    rate = max(RATES)
    times = (1 + np.arange(48 * rate + 1) / rate) / drive
    z = ed._spin_trace(e, c, times)
    if abs(c.sum() - w.sum()) > 1e-9 or not np.all(np.abs(z) <= w.sum() + 1e-9):
        raise ArithmeticError("Spin trace inconsistent with retained mass")
    inf = limits(e, c, rho, drive)
    del c
    q = {}
    initial = float(w @ w)
    for length in (4, 12, 24, 48):
        total = 0.0
        for i in range(0, len(e), 512):
            sl = slice(i, i + 512)
            filt = np.sinc((e[sl, None] - e) * length / drive)
            total += float(np.einsum("ij,ij->", rho[sl], filt**2))
        if not inf["central"]["Q"] - 1e-10 <= total <= initial + 1e-10:
            raise ArithmeticError("Check spectral purity")
        q[str(length)] = total
    return dict(mass=float(w.sum()), initial_purity=initial, trace=z.tolist(), limits=inf, Q=q)


def solve(n, khz):
    axial, drive, nb = ed.TABLE3[n]
    ratio, b = ed.modes(n)
    omega = axial * ratio
    eta = 0.54 * b * np.sqrt(omega[0] / omega)
    lo, hi = CUTS[n]
    boxes = {}
    for nc, cases in ((lo, (("low", lo),)), (hi, (("bridge", lo), ("high", hi)))):
        h = ed.hamiltonian(nc, omega, eta, drive, khz / 1000)
        e, v = ed.eigh(h, overwrite_a=True, driver="evd")
        up = np.ascontiguousarray(v[: len(e) // 2])
        del h, v
        for label, support in cases:
            w = weights(nb, nc, support)
            boxes[label] = dict(nc=nc, support=support, **evaluate(e, up, w, drive))
        del up
    return dict(
        n=n,
        kHz=khz,
        nbar=nb,
        drive_MHz=drive,
        omega_MHz=omega.tolist(),
        eta=eta.tolist(),
        rate=max(RATES),
        tolerance_MHz=TOLS,
        boxes=boxes,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("n", type=int, choices=CUTS)
    parser.add_argument("khz", type=int, choices=KHZ)
    args = parser.parse_args()
    subprocess.run([sys.executable, "-I", ROOT / "tools/verify_notes.py", NOTE], check=True)
    args.out.mkdir(parents=True, exist_ok=True)
    path = args.out / f"n{args.n}_{args.khz}.json"
    if path.exists():
        raise FileExistsError(path)
    rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    result = solve(args.n, args.khz)
    record = dict(
        revision=rev,
        protocol_sha256=sha256((ROOT / "notes" / (NOTE + ".md")).read_bytes()).hexdigest(),
        started_utc=start,
        elapsed_s=time.perf_counter() - clock,
        system=platform.system(),
        machine=platform.machine(),
        python=platform.python_version(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        threads={
            k: os.environ.get(k) for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
        },
        **result,
    )
    data = json.dumps(record, indent=1, allow_nan=False) + "\n"
    with path.open("x", encoding="utf-8") as f:
        f.write(data)
    print(path.name, sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
