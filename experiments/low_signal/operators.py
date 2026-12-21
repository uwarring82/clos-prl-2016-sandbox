# SPDX-License-Identifier: MIT
"""Integrated mixed overlap on the full finite support, for phase-averaged draws."""
import numpy as np
from scipy.linalg.blas import dgemm


def _filter(cycles, steps):
    """Forward triangular kernel, continuous or composite trapezoid on [0,1].

    For z = exp(i x/M), the trapezoid sum uses
    sum_{j=0}^{M-1} (M-j) z^j = M/(1-z) - z (1-z^M)/(1-z)^2.
    Reduce cycles before taking the sine, so sampled aliases also have limit 1.
    """
    if steps:
        cycles = cycles - steps * np.rint(cycles / steps)
    x = 2 * np.pi * cycles
    inv = 1 / steps if steps else 0.
    # Real part sinc²(x/2). Imaginary numerator M sin(x/M) - sin x,
    # with continuous limit x - sin x. Both parts divide by sinc²(x/(2M)).
    diff = steps * np.sin(x / steps) - np.sin(x) if steps else x - np.sin(x)
    small = np.abs(x) < 0.1
    imag = np.divide(2 * diff, x*x, where=~small, out=np.zeros_like(x))
    a = x[small]
    imag[small] = a * ((1-inv**2)/3 - a**2*(1-inv**4)/60
                       + a**4*(1-inv**6)/2520 - a**6*(1-inv**8)/181440)
    f = np.sinc(cycles)**2 + 1j * imag
    return f / np.sinc(cycles / steps)**2 if steps else f


def operators(e, up, w, drive):
    """Return K for T=12 periods at continuous time and 20 or 40 Simpson steps/period.

    e and drive are in MHz. up holds real spin-up eigenvector rows in the
    same Fock order as the raw weights w. Block the energy pairs and contract
    with real BLAS so no complex dimension-by-dimension array is needed.
    """
    if np.iscomplexobj(up) or up.shape != (len(w), len(e)) or np.any(w < 0) or drive <= 0:
        raise ValueError("Check real spin-up rows, thermal weights and drive")
    p = np.ascontiguousarray(up.T * np.sqrt(w), dtype=float)
    out = {}
    for key in ("continuous", "20", "40"):
        m = 0 if key == "continuous" else 12 * int(key)
        re = np.zeros((len(w), len(w)), order="F")
        im = np.zeros_like(re)
        for i in range(0, len(e), 256):
            s = slice(i, i + 256)
            cycles = (e[s, None] - e) * (12 / drive)
            f = _filter(cycles, m)
            if m:
                f = (4 * f - _filter(cycles, m // 2)) / 3
            f *= p[s] @ p.T
            re = dgemm(1., p[s].T, np.ascontiguousarray(f.real) @ p, beta=1., c=re, overwrite_c=1)
            im = dgemm(1., p[s].T, np.ascontiguousarray(f.imag) @ p, beta=1., c=im, overwrite_c=1)
        out[key] = re + 1j * im
    return out


def apply(K, u):
    """One real quadratic form per column of unit phases."""
    return np.einsum('ij,ij->j', u.conj(), K @ u).real


def moments(K):
    """Mean and variance for independent uniform phases, with diagonal removed."""
    variance = 0.
    for i in range(0, len(K), 256):
        block = np.abs(K[i:i+256])
        np.fill_diagonal(block[:, i:], 0.)
        variance += np.einsum("ij,ij->", block, block)
    return float(K.trace().real), float(variance)
