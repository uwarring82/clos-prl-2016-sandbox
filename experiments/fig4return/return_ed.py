# SPDX-License-Identifier: MIT
"""Four-ion return overlaps and continuous-window dimensions in the real Fock gauge."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/fig4time"))
from fig4_ed import TABLE3, _thermal_weights, hamiltonian, modes

LENGTHS = (6, 12, 24)
TOL = 1e-10  # MHz


def _pair(purity, overlap, w):
    if not (np.all(purity > 0) and overlap > 0):
        raise ArithmeticError("Non-positive purity")
    return {"component": float(w @ (1 / purity)), "mixed": float(1 / overlap)}


def _evaluate(energy, up, distributions, drive, block, tol, sample):
    """Reuse the pure component purities, including for the restricted ensemble.

    The mixed overlap uses all energy-basis density matrix elements. Accumulate
    their squares in blocks to avoid simultaneous full-sized density matrices.
    """
    d = len(energy)
    probs = up**2
    count = len(distributions)
    finite = np.zeros((len(LENGTHS), len(up)))
    mixed = np.zeros((count, len(LENGTHS)))
    records = [{} for _ in distributions]
    grouping = {}
    if sample:
        # Thermal mean of pure returns is a diagnostic only. The component
        # dimension averages reciprocals after integrating each component.
        lags = np.arange(241) / (10*drive)
        phase = np.outer(2*np.pi*lags, energy-energy[0])
        waves = [np.cos(phase), np.sin(phase)]
        pure_lag = sum((v @ probs.T)**2 for v in waves) @ distributions[0]
        mix_lag = np.zeros(len(lags))
    for i in range(0, d, block):
        span = slice(i, i+block)
        gap = (energy[span, None]-energy) / drive
        density2 = [((up[:, span].T * w) @ up)**2 for w in distributions]
        if sample:
            for v in waves:
                mix_lag += np.einsum("ij,ij->i", v[:, span] @ density2[0], v)
        for k, length in enumerate(LENGTHS):
            kernel = np.sinc(gap*length)**2
            finite[k] += np.einsum("ij,ij->i", probs[:, span], probs @ kernel.T)
            for j, rho2 in enumerate(density2):
                mixed[j, k] += np.einsum("ij,ij->", rho2, kernel)
    for j, w in enumerate(distributions):
        for k, length in enumerate(LENGTHS):
            records[j][str(length)] = _pair(finite[k], mixed[j, k], w)
    # At infinity, sum over all pairs inside each equal-energy subspace.
    # Computing just populations would miss within-block coherences.
    previous = {}
    for key, threshold in (("inf", tol), ("inf_fine", tol/10), ("inf_coarse", tol*10)):
        starts = np.r_[0, np.flatnonzero(np.diff(energy) > threshold)+1]
        grouping[key] = len(starts)
        signature = starts.tobytes()
        if signature not in previous:
            grouped = probs if len(starts) == d else np.add.reduceat(probs, starts, axis=1)
            pure = np.einsum("ij,ij->i", grouped, grouped)
            populations = np.stack(distributions) @ probs
            overlap = np.einsum("ij,ij->i", populations, populations)
            for a, b in zip(starts, np.r_[starts[1:], d], strict=True):
                if b-a <= 1:
                    continue
                part = up[:, a:b]
                for j, w in enumerate(distributions):
                    matrix = (part.T * w) @ part
                    np.fill_diagonal(matrix, 0)
                    overlap[j] += np.sum(matrix**2)
            previous[signature] = [_pair(pure, overlap[j], w)
                                   for j, w in enumerate(distributions)]
        for record, val in zip(records, previous[signature], strict=True):
            record[key] = val
    returns = {"component": pure_lag.tolist(), "mixed": mix_lag.tolist()} if sample else {}
    return records, returns, grouping


def dimensions(energy, up, weights, drive, block=512, tol=TOL):
    """Dimensions for one distribution, with energy in ordinary MHz."""
    return _evaluate(energy, up, [weights], drive, block, tol, False)[0][0]


def solve(nc, detuning):
    """Compute native and lower-support dimensions in the same four-ion box."""
    if nc < 1 or not np.isfinite(detuning):
        raise ValueError("Invalid cutoff or detuning")
    axial, drive, nb = TABLE3[4]
    ratio, b = modes(4)
    omega = axial*ratio
    eta = .54*b*np.sqrt(omega[0]/omega)
    w, retained = _thermal_weights(4, nc, nb)
    wlo, retained_lo = _thermal_weights(4, nc-1, nb)
    lower = np.zeros((nc+1,)*4)
    lower[(slice(0, nc),)*4] = wlo.reshape((nc,)*4)
    h = hamiltonian(nc, omega, eta, drive, detuning)
    energy, vectors = eigh(h, overwrite_a=True, driver="evd")
    del h
    up = np.ascontiguousarray(vectors[:len(w)])
    del vectors
    (native, restricted), returns, groups = _evaluate(
        energy, up, [w, lower.ravel()], drive, 512, TOL, True)
    np.testing.assert_allclose([returns[k][0] for k in ("component", "mixed")],
                               [1., w @ w], rtol=2e-10, atol=1e-13)
    return dict(n=4, nc=nc, detuning_MHz=detuning, dimension=len(energy),
                retained=retained, restricted_retained=retained_lo, omega_MHz=omega.tolist(),
                eta=eta.tolist(), drive_MHz=drive, nbar=nb, tol_MHz=TOL, energy_groups=groups,
                native=native, restricted=restricted, returns=returns)
