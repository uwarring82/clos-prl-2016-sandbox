# SPDX-License-Identifier: MIT
"""Finite sample variance of a sum of real spectral lines.

Frequencies are in cycles per bare Rabi period. Positive-frequency
coefficients represent 2 Re(c exp(2 pi i f t)). OpenAI Codex, 2026-12-18.
"""
from dataclasses import dataclass

import numpy as np
from scipy.linalg import eigh


@dataclass
class Spectrum:
    f: np.ndarray
    c: np.ndarray
    indices: np.ndarray
    omitted: float
    total: int


def transitions(h, p, drive, limit):
    """Project the thermal signal onto energy gaps and bound the dropped tail."""
    e, v = eigh(h)
    up = v[:len(p)]
    rho = up.conj().T @ (p[:, None]*up)
    z = 2*up.conj().T @ up - np.eye(len(e))
    i, j = np.triu_indices(len(e), 1)
    f = (e[j]-e[i])/drive
    c = rho[i, j]*z[j, i]
    order = np.lexsort((j, i, f, -abs(c)))
    tail = np.cumsum(2*abs(c[order[::-1]]), dtype=np.longdouble)
    drop = np.searchsorted(tail, limit, side='right')
    keep = order[:len(f)-drop]
    omitted = float(tail[drop-1]) if drop else 0.
    return Spectrum(f[keep], c[keep], np.column_stack((i[keep], j[keep])),
                    omitted, len(f))


def kernel(f, rate, length):
    """Average of exp(2 pi i f k/rate) over 0 <= k < rate*length."""
    n = rate*length
    if rate <= 0 or n < 2 or int(n) != n:
        raise ValueError('Need a positive rate and at least two samples')
    u = np.asarray(f, dtype=float)/rate
    u = u-np.rint(u)
    return np.exp(1j*np.pi*(n-1)*u)*np.sinc(n*u)/np.sinc(u)


def centered(a, b, rate, length):
    """Kernel for the second moment minus the product of window means."""
    return kernel(a+b, rate, length)-kernel(a, rate, length)*kernel(b, rate, length)


def components(f, c, starts, rate, length):
    """Columns are constant difference, off-diagonal difference, and sum terms."""
    f, c, starts = map(np.asarray, (f, c, starts))
    if f.ndim != 1 or f.shape != c.shape or starts.ndim != 1:
        raise ValueError('Need conforming lines and a vector of starts')
    n = rate*length
    diff = centered(f[:, None], -f, rate, length)
    sums = centered(f[:, None], f, rate, length)
    # Both ordered pairs are in the matrix products, including each self pair once.
    output = np.empty((len(starts), 3))
    output[:, 0] = abs(c)**2 @ diff.diagonal().real
    np.fill_diagonal(diff, 0)
    for k in range(0, len(starts), 256):
        sl = slice(k, k+256)
        a = c*np.exp(2j*np.pi*starts[sl, None]*f)
        output[sl, 1] = ((a @ diff)*a.conj()).sum(axis=1).real
        output[sl, 2] = ((a @ sums)*a).sum(axis=1).real
    return output*(2*n/(n-1))


def sinusoid(lines, i, j, kind, rate, length):
    """Frequency and complex amplitude of individual unordered covariance terms."""
    a, b = lines.f[i], lines.f[j]
    c, d = lines.c[i], lines.c[j]
    if kind == 'difference':
        b, d = -b, d.conj()
    elif kind != 'sum':
        raise ValueError('Unknown frequency combination')
    n = rate*length
    factor = np.where(i == j, 2., 4.)*n/(n-1)
    return a+b, factor*c*d*centered(a, b, rate, length)


def leaders(spectra, rate, length, count):
    """Rank amplitudes with prescribed tie breaks, excluding the constant diagonal."""
    ranked = []
    for det, lines in enumerate(spectra):
        for kind in ('difference', 'sum'):
            i, j = np.triu_indices(len(lines.f), int(kind == 'difference'))
            _, coef = sinusoid(lines, i, j, kind, rate, length)
            mag = np.abs(coef)
            for k in np.argsort(-mag, kind='stable')[:count]:
                ranked.append((-mag[k], det, kind, int(i[k]), int(j[k])))
    return [row[1:] for row in sorted(ranked)[:count]]
