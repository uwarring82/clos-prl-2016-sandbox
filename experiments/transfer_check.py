# SPDX-License-Identifier: MIT
"""Cross-check the reduced model without using the full target dynamics.

Rank Laguerre-derived lines independently, evaluate the real signal and
convolve with a sampled comb. Also replay the centered pair expansion at
extrema and class boundaries. OpenAI Codex, 2026-12-18, for human review.
"""
import numpy as np

from reversal_check import Q, sample_sd
from spectral import components
from spectral_check import lines as laguerre_lines


def prepare(cutoff, k, lines, x):
    """Check selected pairs and build both reduced traces on the absolute clock."""
    x = np.asarray(x)
    if (len(lines) != 2 or k < 1 or x.ndim != 1 or not len(x) or len(x) % Q
            or not np.isfinite(x[0]) or not np.all(np.diff(x) == 1/Q)):
        raise ValueError('Need two spectra and a regular fine clock')
    channels, errors = [], []
    for det, selected in zip((0., .7), lines, strict=True):
        f, c, labels = laguerre_lines(cutoff, det)
        f, c = f[:k], c[:k]
        if len(f) != k or not np.array_equal(labels[:k], selected.indices[:k]):
            raise ValueError('Independent line ranking differs')
        errors.append([max(abs(f-selected.f[:k])), max(abs(c-selected.c[:k]))])
        # These independent coefficients are real in the rephased basis.
        # The static part cancels in every centered variance.
        z = np.empty(len(x))
        for start in range(0, len(x), 4096):
            sl = slice(start, start+4096)
            z[sl] = np.cos(np.outer(2*np.pi*x[sl], f)) @ (2*c)
        channels.append((f, c, z))
    return x, channels, np.max(errors, axis=0)


def _classes(d, band):
    return np.where(d < -band, -1, np.where(d > band, 1, 0))


def check(replay, rate, length, sd, band=.001, tolerance=1e-8):
    """Compare every start including the last complete start. Rows are zero, plus."""
    x, channels, line_errors = replay
    size = len(x)-length*Q+1
    if (rate <= 0 or Q % rate or length*rate < 2 or size < 1 or sd.shape != (2, size)
            or not np.all(np.isfinite(sd) & (sd >= 0)) or not np.isfinite(band) or band < 0):
        raise ValueError('Invalid rate, length, SD grid or band')
    second = np.array([sample_sd(z, rate, length) for _, _, z in channels])
    d, other = sd[1]-sd[0], second[1]-second[0]
    errors = np.max(abs(np.vstack([sd-second, d-other])), axis=1)
    labels = _classes(d, band)
    mismatches = np.count_nonzero(labels != _classes(other, band))
    if mismatches:
        raise ValueError(f'Independent reduced labels disagree at {mismatches} starts')

    # Both sides of every class change, including near ties, plus all
    # global extrema. The kernel uses the actual sample cadence.
    edges = np.flatnonzero(np.diff(labels))
    rows = np.vstack([sd, d])
    idx = np.unique(np.r_[0, size-1, rows.argmin(axis=1), rows.argmax(axis=1), edges, edges+1])
    kernel = np.array([np.sqrt(components(f, c, x[idx], rate, length).sum(axis=1))
                       for f, c, _ in channels])
    pair_error = np.max(abs(rows[:, idx]-np.vstack([kernel, kernel[1]-kernel[0]])))
    worst = np.max(np.r_[errors, pair_error, line_errors])
    if not np.isfinite(worst) or not worst < tolerance:
        raise ValueError(f'Independent reduced replay mismatch: {worst}')
    return dict(lines_per_detuning=len(channels[0][0]),
                max_frequency_error=float(line_errors[0]),
                max_coefficient_error=float(line_errors[1]),
                checked_starts=size, label_mismatches=int(mismatches),
                max_sd_zero_plus_d_errors=errors.tolist(),
                kernel_starts=len(idx), max_kernel_error=float(pair_error),
                max_abs_error=float(worst))
