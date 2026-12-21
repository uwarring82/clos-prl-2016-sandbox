# SPDX-License-Identifier: MIT
"""Fixed-sample purity calibration. One row is one independent phase batch."""
from math import sqrt

import numpy as np
from scipy.stats import norm, t

Z = float(norm.ppf(0.975))


def _coverage(lo, hi, target):
    hits = int(np.count_nonzero((lo <= target) & (target <= hi)))
    n = len(lo)
    p = hits / n
    center = (hits + Z**2 / 2) / (n + Z**2)
    radius = Z * sqrt(n * p * (1 - p) + Z**2 / 4) / (n + Z**2)
    return dict(hits=hits, coverage=p,
                wilson95=[max(0.0, center - radius), min(1.0, center + radius)])


def _interval(q, half, grid, continuous):
    lo, hi = q - half, q + half
    # Inversion reverses endpoints. Nonpositive lower limits give no finite
    # upper bound on inverse purity or gain, but still count toward coverage.
    return dict(grid=_coverage(lo, hi, grid), continuous=_coverage(lo, hi, continuous),
                mean_width=float(np.mean(hi - lo)),
                unbounded_inverse_fraction=float(np.mean(lo <= 0)))


def _summary(samples, grid, continuous, initial, known_var):
    m = samples.shape[1]
    q = samples.mean(axis=1)
    if np.any(q <= 0):
        raise ValueError("Cannot invert a nonpositive batch mean")
    sd = samples.std(axis=1, ddof=1)
    student = _interval(q, t.ppf(0.975, m-1) * sd / sqrt(m), grid, continuous)
    # Invert only after averaging the m draws in each independent experiment.
    inverse = 1 / q
    result = dict(mean=float(q.mean()), sample_cv=float(samples.std(ddof=1) / q.mean()),
                  inverse_mean=float(inverse.mean()), gain_mean=float(initial * inverse.mean()),
                  student=student)
    for name, target in (("grid", grid), ("continuous", continuous)):
        bias = float(inverse.mean() - 1 / target)
        result[name] = dict(bias=float(np.mean(q-target)), rmse=float(np.sqrt(np.mean((q-target)**2))),
                            inverse_bias=bias, inverse_relative_bias=bias * target,
                            gain_bias=bias * initial)
    if known_var is not None:
        result["exact_cv"] = sqrt(known_var) / grid
        result["normal"] = _interval(q, Z * sqrt(known_var / m), grid, continuous)
    return result


def score(x20, x40, y20, y40, exact, initial):
    """Compare X and Y across nested prefixes. Inputs are already integrated.

    exact contains (mean, single-draw Y variance) at 'continuous', '20', '40'.
    Bias and RMSE are in raw purity units unless explicitly labelled otherwise.
    """
    exact = {k: tuple(map(float, exact[k])) for k in ("continuous", "20", "40")}
    initial = float(initial)
    if not (np.isfinite(initial) and initial > 0 and
            all(np.isfinite([q, v]).all() and q > 0 and v >= 0 for q, v in exact.values())):
        raise ValueError("Invalid reference purity or variance")
    samples = [np.asarray(a, dtype=float) for a in (x20, x40, y20, y40)]
    shape = samples[0].shape
    if (len(shape) != 2 or not shape[0] or shape[1] < 16 or
            any(a.shape != shape or not np.isfinite(a).all() or np.any(a < 0) for a in samples)):
        raise ValueError("Need matched finite nonnegative batches of at least 16 draws")
    continuous = exact["continuous"][0]
    results = {}
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        for label, a in zip(("X20", "X40", "Y20", "Y40"), samples, strict=True):
            grid, var = exact[label[1:]]
            results[label] = {
                str(m): _summary(a[:, :m], grid, continuous, initial, var if label[0] == "Y" else None)
                for m in (8, 16, 32, 64) if m <= shape[1]
            }
    primary = results["Y40"]["16"]
    checks = {f"{k}_coverage": 0.93 <= primary["student"][k]["coverage"] <= 0.97
              for k in ("grid", "continuous")}
    checks["quadrature"] = abs(exact["40"][0] / continuous - 1) <= 1e-4
    checks["inverse_bias"] = abs(primary["continuous"]["inverse_relative_bias"]) <= 0.01
    return dict(passed=all(checks.values()), checks=checks, exact=exact, initial=initial,
                batches=shape[0], results=results)
