# SPDX-License-Identifier: MIT
"""Twelve-period mixed purity and frozen five-ion comparisons in raw units."""
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.stats import t

FROZEN = json.loads((Path(__file__).resolve().parents[2] / "results/fig4prep/frozen.json").read_bytes())
FIVE = FROZEN["five"]
FIT = FROZEN["models"]["12"]["both"]


def integrals(overlap):
    """One triangular lag integral per draw at 20 and 40 intervals per period."""
    y = np.asarray(overlap, dtype=float)
    if y.ndim != 2 or y.shape[1] != 481 or not np.isfinite(y).all() or np.any(y < 0):
        raise ValueError("Expected finite nonnegative Y at 481 lags per draw")
    f = 2 * (1 - np.arange(481) / 480) * y
    return simpson(f[:, 0:481:2], dx=1/240, axis=1), simpson(f, dx=1/480, axis=1)


def label(interval, envelope):
    """Judge the whole interval. A missing upper endpoint denotes +infinity."""
    lo, hi = interval["lo"], interval["hi"]
    left, right = envelope
    if lo > right or (hi is not None and hi < left):
        return "outside"
    if lo >= left and hi is not None and hi <= right:
        return "inside"
    return "unresolved"


def inverse(lo, hi, numerator):
    return dict(lo=numerator / hi, hi=numerator / lo if lo > 0 else None)


def summarize(overlap, mass, initial):
    """Pointwise Student intervals on Q, then invert. Keep conditional SD descriptive."""
    coarse, fine = integrals(overlap)
    m = len(fine)
    mass, initial = float(mass), float(initial)
    full = 1 / FIVE["B_full"]
    if m not in (16, 64) or not 0 < mass <= 1+1e-12 or not 0 < initial <= min(mass**2, full)+1e-14:
        raise ValueError("Check draw count and retained raw thermal weights")
    mean = float(fine.mean())
    if not np.isfinite(mean) or mean <= 0:
        raise ValueError("Expected a positive mean purity")
    se = float(fine.std(ddof=1) / sqrt(m))
    radius = float(t.ppf(.975, m-1)) * se
    lo, hi = mean-radius, mean+radius
    q = dict(estimate=mean, lo=lo, hi=hi)
    d = dict(estimate=1/mean, **inverse(lo, hi, 1.))
    g = dict(estimate=initial/mean, **inverse(lo, hi, initial))

    # Conditional on fixed dynamics, the omitted preparation contributes a
    # positive operator of Hilbert-Schmidt norm at most sqrt(full - initial).
    tail = max(0., full-initial)
    high = (sqrt(hi)+sqrt(tail))**2
    support = dict(omitted_initial_purity=tail, Q=dict(lo=max(0., lo), hi=high),
                   D=inverse(lo, high, 1.), G=inverse(lo, high, full))
    # Only the historical conditional SD fit uses B_full with a box gain.
    prediction = exp(FIT["a"]) * FIVE["B_full"]**(-FIT["b"]) * g["estimate"]**(-FIT["g"])
    q20 = float(coarse.mean())
    shift = q20 / mean - 1
    return dict(draws=m, mass=mass, initial=initial, B_raw=1/initial, B_full=FIVE["B_full"],
                Q=q, Q_se=se, Q20=q20, quadrature_relative=shift, quadrature_flag=abs(shift) > 1e-4,
                D=d, G=g, conditional_sd=prediction, support=support,
                D_label=label(d, FIVE["12"]["D_range"]), G_label=label(g, FIVE["12"]["G_range"]),
                infinite_ceiling_conflict=d["lo"] > FIVE["inf"]["D_range"][1])
