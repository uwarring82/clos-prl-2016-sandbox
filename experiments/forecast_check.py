# SPDX-License-Identifier: MIT
"""Independent three-beat coefficients for 0687759. OpenAI Codex, 2026-12-18."""
import numpy as np

from spectral_check import lines


def coefficients(cutoff, rate, length):
    """Sample three Laguerre-derived lines from the window start and center each.

    The upper triangle gives signed frequency differences in protocol order.
    Conjugate partners and the two orders of each pair give a factor of four.
    """
    f, c, pairs = lines(cutoff, .70)
    index = {tuple(pair): i for i, pair in enumerate(pairs)}
    selected = [index[pair] for pair in ((1, 2), (3, 4), (5, 6))]
    n = rate*length
    phase = np.outer(2*np.pi*np.arange(n)/rate, f[selected])
    samples = c[selected]*np.exp(1j*phase)
    samples -= samples.mean(axis=0)
    products = samples.T @ samples.conj()
    return 4*products[np.triu_indices(3, 1)]/(n-1)
