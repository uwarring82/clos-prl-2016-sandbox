# SPDX-License-Identifier: MIT
"""Benchmark the mixed-state return overlap against complex dense ED.

All traces use unnormalised product thermal weights. Initial total-excitation
caps never restrict the propagation basis. Times are in drive periods.
"""
import json
from pathlib import Path
import sys
from time import perf_counter

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "bench/methods"), str(ROOT / "numerics")]
from chain import modes  # noqa: E402
from clos_ed import hamiltonian  # noqa: E402
from propagators import SpinModes, TABLE3, thermal_weights  # noqa: E402

LAG_LIMIT = 1e-9
PURITY_LIMIT = 1e-5
TOL = 1e-14


def propagate(model, weights, steps, dt):
    """Propagate each occupied Fock column once, for several nested supports."""
    cols = np.flatnonzero(np.any(weights > 0, axis=0))
    w = weights[:, cols]
    x = np.zeros((2, model.d, cols.size), complex)
    x[0, cols, np.arange(cols.size)] = 1
    overlap = np.empty((len(w), steps + 1))
    self_only = np.empty_like(overlap)
    drift = 0.0
    for i in range(steps + 1):
        if i:
            x = model.step(x, dt, tol=TOL)
        drift = max(drift, np.max(np.abs(np.sum(np.abs(x)**2, axis=(0, 1)) - 1)))
        # R = sum_ab p_a p_b |<up,a|U|up,b>|^2, including a != b.
        transitions = np.abs(x[0, cols])**2
        overlap[:, i] = np.sum((w @ transitions) * w, axis=1)
        self_only[:, i] = (w**2) @ transitions.diagonal()
    return overlap, self_only, float(drift)


def spectral(energies, up, weights, times):
    """Complex pinned basis. Physical times in microseconds, energies in MHz."""
    rho = up.conj().T @ (weights[:, None] * up)
    coeff = np.abs(rho)**2
    phase = np.exp(-2j * np.pi * np.outer(times, energies))
    overlap = np.sum((phase @ coeff) * phase.conj(), axis=1).real
    kernel = np.sinc((energies[:, None] - energies) * times[-1])**2
    return overlap, float(np.sum(coeff * kernel))


def purity(overlap):
    """The triangular average over a unit interval in scaled lag tau/T."""
    u = np.linspace(0, 1, len(overlap))
    return float(2 * simpson((1 - u) * overlap, x=u))


def bracket(q, omitted_p2, mass):
    """Bound completion at fixed dynamics. The averaging map contracts HS norm.

    The two averaged states are positive so their cross term is nonnegative.
    This interval does not bound changes to the Hamiltonian or basis.
    """
    if omitted_p2 < -1e-14:
        raise ValueError("negative omitted purity")
    tail = max(0.0, float(omitted_p2))
    upper = float((np.sqrt(q) + np.sqrt(tail))**2)
    return dict(omitted_p2=tail, Q_raw=[q, upper],
                D_normalised=[mass**2 / upper, mass**2 / q])


def summary(q, w):
    mass = float(w.sum())
    return dict(mass=mass, p2=float(w @ w), components=int(np.count_nonzero(w)),
                Q_raw=q, inverse_Q_raw=1 / q, D_normalised=mass**2 / q)


def compare(omega, b, eta_single, drive, detuning, nbar, nc, caps, periods=6, rate=40):
    """One dynamics box. Use a single block for all initial supports."""
    n = len(omega)
    if not caps or min(caps) < 0 or max(caps) > nc or (periods * rate) % 4:
        raise ValueError("need complete supports and even nested Simpson grids")
    steps = periods * rate
    times = np.arange(steps + 1) / (rate * drive)
    eta = eta_single * np.asarray(b) * np.sqrt(omega[0] / np.asarray(omega))
    start = perf_counter()
    model = SpinModes(omega, eta, drive, [nc] * n, wz=detuning)
    p = thermal_weights(nbar, model.levels, renormalise=False)
    total = np.indices(model.q).sum(axis=0).ravel()
    weights = np.array([p * (total <= cap) for cap in caps])
    traces, diagonal, drift = propagate(model, weights, steps, times[1])
    split = perf_counter()

    h = hamiltonian(n, nc, omega, eta_single, drive, detuning, weights=b)
    e, v = eigh(h)
    up = v[:model.d]
    _, native = spectral(e, up, p, times)
    box = summary(native, p)
    initial_p2 = float(np.prod(1 / (1 + 2 * np.asarray(nbar))))
    results = []
    for cap, w, trace, diag in zip(caps, weights, traces, diagonal):
        ref, q = spectral(e, up, w, times)
        core = summary(q, w)
        finite = bracket(q, box["p2"] - core["p2"], box["mass"])
        if not (q - 1e-13 <= native <= finite["Q_raw"][1] + 1e-13):
            raise ArithmeticError("full box lies outside the support bound")
        infinite = bracket(q, initial_p2 - core["p2"], 1.)
        lag_err = float(np.max(np.abs(trace - ref)) / ref[0])
        fine, coarse = purity(trace), purity(trace[::2])
        err = abs(fine / q - 1)
        results.append(dict(
            cap=cap, ed=core, box_completion=finite, thermal_completion_fixed_H=infinite,
            lag_max_over_R0=lag_err, R_matrix_free=trace.tolist(), R_ed=ref.tolist(),
            Q_self_only=purity(diag), Q_coarse=coarse, Q_fine=fine,
            coarse_relative_error=abs(coarse / q - 1), fine_relative_error=err,
            passed=lag_err <= LAG_LIMIT and err <= PURITY_LIMIT))
    return dict(nc=nc, dimension=model.dim, intervals_per_period=rate, native_ed=box,
                max_column_norm2_drift=drift, chebyshev_block_actions=model.matvecs,
                matrix_free_seconds=split - start, reference_and_scoring_seconds=perf_counter() - split,
                cores=results)


def study(n, cuts, caps):
    axial, drive, nbar = TABLE3[n]
    ratio, b = modes(n)
    omega = axial * ratio
    eta_single, detuning, periods = 0.54, 0.70, 6
    args = (omega, b, eta_single, drive, detuning, nbar)
    boxes = []
    for nc in cuts:
        run = compare(*args, nc, caps, periods)
        if not all(row["passed"] for row in run["cores"]):
            run["refinement"] = compare(*args, nc, caps, periods, rate=80)
        boxes.append(run)
    small, large = boxes
    shifts = []
    for a, z in zip(small["cores"], large["cores"]):
        shifts.append(dict(cap=a["cap"], Q_large_over_small_minus_one=
                           z["ed"]["Q_raw"] / a["ed"]["Q_raw"] - 1))
    return dict(n=n, omega_MHz=omega.tolist(), amplitudes=b.tolist(), eta_single=eta_single,
                drive_MHz=drive, detuning_MHz=detuning, nbar=nbar, periods=periods,
                fixed_support_shifts=shifts, boxes=boxes)


if __name__ == "__main__":
    result = dict(chebyshev_tol=TOL, lag_limit=LAG_LIMIT, purity_limit=PURITY_LIMIT,
                  studies=[study(2, (6, 8), (5, 6)), study(3, (4, 5), (3, 4))])
    print(json.dumps(result, indent=2, allow_nan=False))
