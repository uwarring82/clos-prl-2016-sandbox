"""Supplement the unmodified presets with entanglement diagnostics.

From the repository root, run
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I explorer/entanglement_data.py
"""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import eigh, eigvalsh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from entanglement import entanglement
from presets import preset
from reference import clos_ed, entropy, reduced


def chunk(n, start, stop):
    """Replay the cached trace from the pinned Hamiltonian and thermal weights."""
    data = json.loads((HERE / f"preset{n}.json").read_text(encoding="utf-8"))
    cfg = preset(n)
    if cfg != data["config"] or cfg["steps"] != len(data["frames"]):
        raise ValueError("cache and preset configuration disagree")
    k = cfg["nc"]
    dims = (2,) + (k+1,)*n
    w = np.asarray(cfg["omega"])
    weights = np.asarray(cfg["eta"]) * np.sqrt(w/w[0])
    h = clos_ed.hamiltonian(n, k, w, 1, cfg["drive"], cfg["det"], weights)
    p, _ = clos_ed._thermal_weights(n, k, cfg["nbar"])
    d = p.size
    e, v = eigh(h)
    initial = v[:d] if cfg["spin"] == 1 else v[d:]
    weighted = initial.conj().T * np.sqrt(p)
    angular = 2*np.pi*(e-e[0])
    full_s = entropy(p)
    out = []
    worst = 0.0
    for i in range(start, stop):
        f = data["frames"][i]
        t = cfg["cycles"]*i / ((cfg["steps"]-1)*cfg["drive"])
        if abs(t-f["t"]) > 1e-12:
            raise ArithmeticError("time grid changed")
        states = v @ (np.exp(-1j*angular*t)[:, None]*weighted)
        rho = states @ states.conj().T
        z = 2*float(rho[:d, :d].trace().real)-1
        spin_s = entropy(eigvalsh(reduced(rho, dims, [0])))
        env_s = entropy(eigvalsh(reduced(rho, dims, range(1, n+1))))
        worst = max(worst, abs(z-f["z"]), abs(spin_s+env_s-full_s-f["total"]))
        out.append(entanglement(rho, states, dims, [spin_s], env_s, full_s))
    if worst > 1e-9:
        raise ArithmeticError("cached spin trace or joint information disagrees")
    return out, worst


def generate(n, workers):
    start = time.perf_counter()
    parts = np.linspace(0, preset(n)["steps"], workers+1, dtype=int)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        tasks = [pool.submit(chunk, n, int(i), int(j)) for i, j in zip(parts, parts[1:])]
        rows, errors = zip(*(task.result() for task in tasks))
    out = [sample for block in rows for sample in block]
    path = HERE / f"entanglement{n}.json"
    path.write_text(json.dumps(out, allow_nan=False, separators=(",", ":"))+"\n",
                    encoding="utf-8")
    print(f"{path.name} {len(out)} samples, {workers} processes, "
          f"max consistency residual {max(errors):.3g}, "
          f"{time.perf_counter()-start:.2f} s", flush=True)


if __name__ == "__main__":
    for n in (list(map(int, sys.argv[1:])) or [1, 2, 3]):
        generate(n, {1: 1, 2: 4, 3: 2}[n])
