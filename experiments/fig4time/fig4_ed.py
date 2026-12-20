# SPDX-License-Identifier: MIT
"""Dense spin fluctuations and two inverse purities in a truncated oscillator box.

Energies are ordinary frequencies in MHz. Times given to solve() are in bare
Rabi periods. The state starts spin-up at time zero with a product of thermal
mode probabilities renormalised in the box. This uses the benchmark's projected
exponential and the real Fock gauge, distinct from the historical polynomial.
"""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "numerics"), str(ROOT / "bench/methods")]
from chain import modes
from clos_ed import _thermal_weights
from propagators import TABLE3, real_displacement


def hamiltonian(nc, omega, eta, drive, detuning):
    """Real symmetric H/h in MHz, spin-up first. Apply the phase per oscillator."""
    displacement = np.ones((1, 1))
    diagonal = np.zeros(1)
    for w, coupling in zip(omega, eta, strict=True):
        displacement = np.kron(displacement, real_displacement(nc, coupling))
        diagonal = np.add.outer(diagonal, w * np.arange(nc + 1)).ravel()
    m = len(diagonal)
    h = np.zeros((2*m, 2*m), order="F")
    np.fill_diagonal(h, np.r_[diagonal + detuning/2, diagonal - detuning/2])
    displacement *= drive/2
    h[:m, m:] = displacement
    h[m:, :m] = displacement.T
    return h


def _spin_trace(energy, coefficients, times_us):
    """Evaluate the energy-gap sum in batches without a time × gap array."""
    z = np.zeros(len(times_us))
    for j in range(0, len(z), 128):
        span = slice(j, j+128)
        phase = np.outer(2*np.pi*times_us[span], energy - energy[0])
        for fn in (np.cos, np.sin):
            waves = fn(phase)
            z[span] += np.einsum("ij,ij->i", waves, waves @ coefficients)
    return z


def _window_dimensions(energy, probs, rho2, weights, duration_us, block=512):
    """Integrate the lag kernel exactly in time, accumulating blocks of rows.

    K_ij = sinc²(pi (E_i-E_j) T/h) in the unnormalised sinc convention.
    probs[a,i] is the eigenstate probability for the pure Fock component a.
    rho2 contains elementwise |rho_ij|² for the mixture in the energy basis.
    """
    purities = np.zeros(len(weights))
    mixed = 0.
    for i in range(0, len(energy), block):
        span = slice(i, i+block)
        kernel = np.sinc((energy[span, None] - energy) * duration_us)
        np.square(kernel, out=kernel)
        purities += np.einsum("ij,ij->i", probs[:, span], probs @ kernel.T)
        mixed += np.einsum("ij,ij->", rho2[span], kernel)
    return float(weights @ (1 / purities)), float(1 / mixed)


def _collapse(matrix, starts):
    """Sum a matrix over all pairs of eigenspaces."""
    return np.add.reduceat(np.add.reduceat(matrix, starts, axis=0), starts, axis=1)


def _sorted_lines(energy, coeff):
    """One amplitude for every unordered pair of distinct energy levels."""
    n = len(energy)
    gaps = np.empty(n * (n-1) // 2)
    amps = np.empty_like(gaps)
    offset = 0
    for i in range(1, n):
        span = slice(offset, offset+i)
        gaps[span] = energy[i] - energy[:i]
        amps[span] = coeff[i, :i]
        offset += i
    order = np.argsort(gaps, kind="stable")
    return gaps[order], amps[order]


def _gap_sd(gaps, amps, tol):
    """Sum amplitudes of equal positive gaps before squaring, then include ±g."""
    if len(gaps) == 0:
        return 0., 0
    starts = np.r_[0, np.flatnonzero(np.diff(gaps) > tol) + 1]
    grouped = np.add.reduceat(amps, starts)
    return float(np.sqrt(2 * (grouped @ grouped))), len(starts)


def _infinite(energy, probs, rho2, weights, coeff, tol):
    """Continuous infinite-time SD, mean inverse component purity and inverse mixed purity.

    Numerically equal adjacent energies (then adjacent ordered gaps) form
    connected groups at absolute tolerance tol in MHz. Use the group centroid
    for gaps. Vary tolerance by a decade each way to expose sensitivity.
    """
    lines = None
    result = {"tol_MHz": float(tol)}
    for suffix, threshold in (("", tol), ("_fine", tol/10), ("_coarse", tol*10)):
        starts = np.r_[0, np.flatnonzero(np.diff(energy) > threshold) + 1]
        if len(starts) == len(energy):
            if lines is None:
                lines = _sorted_lines(energy, coeff)
            sd, count = _gap_sd(*lines, threshold)
            p, mixed = probs, rho2.trace()
        else:
            p = np.add.reduceat(probs, starts, axis=1)
            mixed = _collapse(rho2, starts).trace()
            levels = np.add.reduceat(energy, starts) / np.diff(np.r_[starts, len(energy)])
            sd, count = _gap_sd(*_sorted_lines(levels, _collapse(coeff, starts)), threshold)
        pure = np.einsum("ij,ij->i", p, p)
        result["d_component_inf" + suffix] = float(weights @ (1 / pure))
        result["d_mixed_inf" + suffix] = float(1 / mixed)
        result["sd_inf" + suffix] = sd
        result["energy_groups" + suffix] = len(starts)
        result["gap_groups" + suffix] = count
    return result


def observables(energy, up, weights, drive, lengths, rates, start, tol):
    """Take sorted energies and the spin-up rows of a real eigenvector matrix."""
    if not (len(lengths) and len(rates) and all(t > 0 for t in lengths) and
            np.isfinite([drive, start, tol]).all() and drive > 0 and tol > 0 and start >= 0):
        raise ValueError("Invalid time grid, drive or tolerance")
    if any(not isinstance(rate, int) or rate < 1 for rate in rates):
        raise ValueError("Expected integer sampling rates")
    finest = max(rates)
    if any(finest % rate or any(int(t*rate) != t*rate for t in lengths) for rate in rates):
        raise ValueError("Expected nested grids with both endpoints")
    rho2 = up.T @ (weights[:, None] * up)
    coeff = up.T @ up
    coeff *= 2
    coeff.flat[::len(energy)+1] -= 1
    coeff *= rho2
    # Symmetric real rho and spin matrices. Remove roundoff asymmetry when
    # using only one triangle in the grouped-gap calculation.
    coeff = (coeff + coeff.T) * 0.5
    np.square(rho2, out=rho2)
    probs = np.square(up)
    x = start + np.arange(int(max(lengths)*finest)+1) / finest
    z = _spin_trace(energy, coeff, x / drive)
    if abs(coeff.sum()-1) > 1e-9 or not np.all(np.abs(z) <= 1+1e-9):
        raise ArithmeticError("Invalid initial spin or unphysical trace")
    windows = []
    for length in lengths:
        component, mixed = _window_dimensions(energy, probs, rho2, weights, length / drive)
        sd = {str(r): float(z[:int(length*finest)+1:finest//r].std(ddof=1)) for r in rates}
        windows.append(dict(length=length, d_component=component, d_mixed=mixed, sd=sd))
    limits = _infinite(energy, probs, rho2, weights, coeff, tol)
    return dict(start=start, samples_per_period=finest, trace=z.tolist(), windows=windows, **limits)


def solve(n, nc, detuning, lengths=(6, 12, 24), rates=(10, 20), start=1.0, tol=1e-10):
    """Compute one Table III setting. nc is the highest retained Fock level per mode."""
    if nc < 0 or not np.isfinite(detuning):
        raise ValueError("Invalid cutoff or detuning")
    axial, drive, nb = TABLE3[n]
    ratio, b = modes(n)
    omega = axial * ratio
    eta = 0.54 * b * np.sqrt(omega[0]/omega)
    w, retained = _thermal_weights(n, nc, nb)
    h = hamiltonian(nc, omega, eta, drive, detuning)
    energy, v = eigh(h, overwrite_a=True, driver="evd")
    del h
    up = np.ascontiguousarray(v[:len(w)])
    del v
    out = observables(energy, up, w, drive, lengths, rates, start, tol)
    return dict(n=n, nc=nc, detuning_MHz=detuning, dimension=len(energy), retained=retained,
                omega_MHz=omega.tolist(), eta=eta.tolist(), drive_MHz=drive, nbar=nb, **out)
