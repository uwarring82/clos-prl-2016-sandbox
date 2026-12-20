# SPDX-License-Identifier: MIT
"""Fixed-window spin statistics and the exact continuous-start variance reference."""

import numpy as np

STARTS = tuple(range(1, 46, 4))
RATES = (20, 40)
WIDTH = 4


def stationary(gaps, amplitudes, drive, rate, width=WIDTH):
    """Mean of the *sample variance* under a uniform, continuous infinite time shift.

    One coefficient for each distinct positive gap in MHz. Opposite-frequency
    coefficients are conjugates. The dephased mean drops out on local centring.
    Wrap only inside the sampling filter, never to merge physical gap lines.
    """
    if len(gaps) != len(amplitudes) or drive <= 0 or rate <= 0 or width <= 0:
        raise ValueError("Invalid spectral input")
    m = width * rate + 1
    total = 0.0
    for i in range(0, len(gaps), 262144):
        sl = slice(i, i + 262144)
        x = (gaps[sl] / (drive * rate) + 0.5) % 1 - 0.5
        keep = np.maximum(0.0, 1 - (np.sinc(m * x) / np.sinc(x)) ** 2)
        total += float(np.abs(amplitudes[sl]) ** 2 @ keep)
    return 2 * m / (m - 1) * total


def windows(trace, rate, mean_inf):
    """Trace starts at period 1. Endpoints are shared by adjacent windows."""
    z = np.asarray(trace, dtype=float)
    if rate not in RATES or z.shape != (48 * rate + 1,) or not np.isfinite(z).all():
        raise ValueError("Expected periods 1 through 49 inclusive")
    out = {}
    for start in STARTS:
        window = z[(start - 1) * rate : (start - 1 + WIDTH) * rate + 1]
        delta = float(window.mean() - mean_inf)
        out[str(start)] = dict(
            sd=float(window.std(ddof=1)),
            mean_offset=delta,
            rms_about_inf=float(np.sqrt(np.mean((window - mean_inf) ** 2))),
        )
    spans = {str(a): float(z[(a - 1) * rate : (a + 11) * rate + 1].std(ddof=1)) for a in (1, 13, 25, 37)}
    return dict(local=out, spans12=spans)
