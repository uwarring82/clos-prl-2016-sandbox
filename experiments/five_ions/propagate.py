# SPDX-License-Identifier: MIT
"""One raw-weight spin and mixed-overlap trajectory with paired occupation phases."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bench/methods"))
from propagators import TABLE3, chain_parameters, thermal_weights
from replay_phases import RealFactors

CUTS = {"low": (3, 9, 10, 7, 19), "main": (5, 11, 12, 9, 21)}
CUTS["bridge"] = CUTS["main"]


def _shape(box):
    return tuple(c + 1 for c in CUTS[box])


def weights(box):
    """The bridge uses the low preparation and readout in the main dynamics box."""
    support = _shape("low" if box == "bridge" else box)
    p = thermal_weights(TABLE3[5][2], support, renormalise=False)
    if box != "bridge":
        return p
    w = np.zeros(_shape(box))
    w[tuple(slice(q) for q in support)] = p.reshape(support)
    return w.ravel()


def _phases(khz, box, draw):
    # Draw once on the same primary lattice, then crop by tuple before flattening.
    rng = np.random.Generator(np.random.PCG64([20261221, 5, khz, draw, 49]))
    full = rng.random(_shape("main"))
    grid = full[tuple(slice(q) for q in _shape(box))]
    return np.exp(2j * np.pi * grid.ravel())


def propagate(khz, box, draw):
    """Propagate spin-up to period 49. The first 12 periods also give Y at 40/period."""
    params = chain_parameters(5, *TABLE3[5])
    model = RealFactors(params["omega"], params["eta"], params["Om"], CUTS[box], wz=khz/1000)
    w = weights(box)
    mass, initial = float(w.sum()), float(w @ w)
    state = np.zeros((2, model.d, 1), dtype=complex)
    state[0, :, 0] = np.sqrt(w) * _phases(khz, box, draw)
    spin, overlap = [], []
    drift = 0.
    for j in range(12*40 + 37*20 + 1):
        if j:
            rate = 40 if j <= 480 else 20
            state = model.step(state, 1/(rate*model.Om), tol=1e-14)
        pop = np.abs(state[:, :, 0])**2
        up, down = pop.sum(axis=1)
        error = abs(up + down - mass)
        if not error <= 1e-8:
            raise ArithmeticError(f"Invalid trajectory norm at step {j}: drift {error}")
        drift = max(drift, error)
        if j <= 480:
            overlap.append(float(w @ pop[0]))
        if j > 480 or j % 2 == 0:
            spin.append(float(up-down))
    if not (np.isfinite(spin).all() and np.isfinite(overlap).all()):
        raise ArithmeticError("Nonfinite trajectory")
    return dict(spin=spin, overlap=overlap, norm_drift=float(drift),
                matvecs=int(model.matvecs), mass=mass, initial=initial)
