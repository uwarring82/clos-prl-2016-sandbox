# SPDX-License-Identifier: MIT
"""Cross-draw temporal variances, paired jackknife intervals and fixed-grid calibration."""
import numpy as np
from scipy.stats import t

STARTS = (9, 21, 33, 37, 41, 45)
DRAWS = 16
CRITICAL = float(t.ppf(.975, DRAWS - 1))


def components(paths):
    """Shape (windows, draws, time). Return U, all delete-one values and plug-in."""
    c = paths - paths.mean(axis=-1, keepdims=True)
    _, m, length = c.shape
    if m < 3 or length < 2:
        raise ValueError("Too few draws or time points")
    total = c.sum(axis=1)
    square = np.einsum("wrt,wrt->wr", c, c)
    norm = np.einsum("wt,wt->w", total, total)
    pairs = norm - square.sum(axis=1)
    deleted = pairs[:, None] - 2 * (np.einsum("wrt,wt->wr", c, total) - square)
    return (pairs / (m * (m-1) * (length-1)),
            deleted / ((m-1) * (m-2) * (length-1)),
            norm / (m*m * (length-1)))


def measure(paths, ed, n):
    """Keep the original phase noise, including covariance across windows.

    Each entry stores truth, cross-draw estimate, jackknife SE and plug-in.
    Delta means later variance minus the same batch's variance at start 9.
    """
    if n not in (2, 4) or ed.shape != (len(STARTS), 81) or paths.shape != (len(STARTS), DRAWS, 81):
        raise ValueError("Wrong spin grid")
    if not np.isfinite(paths).all() or not np.isfinite(ed).all():
        raise ValueError("Nonfinite spin")
    residual = paths - ed[:, None, :]
    truth = ed.var(axis=1, ddof=1)
    out = {}

    def record(label, target, series):
        v, loo, plugin = components(series)
        for k, a in enumerate(STARTS):
            if k == 0 and label != "physical":
                continue
            def entry(y, estimate, deletes, naive):
                se = deletes.std(ddof=1) * (DRAWS - 1) / np.sqrt(DRAWS)
                return [float(x) for x in (y, estimate, se, naive)]
            out[f"{label}/V{a}"] = entry(target[k], v[k], loo[k], plugin[k])
            if k:
                out[f"{label}/D{a}"] = entry(target[k]-target[0], v[k]-v[0],
                                            loo[k]-loo[0], plugin[k]-plugin[0])

    record("physical", truth, paths)
    if n == 2:
        # Exact null, with the original joint random deviations about the two means.
        record("null", np.full_like(truth, truth[0]), residual + ed[0])
    else:
        for label, sd in (("weak", .03), ("zero", 0.)):
            signal = ed - ed.mean(axis=1, keepdims=True)
            signal[1:] *= sd / np.sqrt(truth[1:, None])
            signal[0] = ed[0]
            record(label, np.r_[truth[0], np.full(len(STARTS)-1, sd**2)],
                   residual + signal[:, None, :])
    return out


def _metrics(data):
    """One or more equally weighted settings, each with independent batches."""
    y, v, se, plugin = np.moveaxis(data, -1, 0)
    if not np.isfinite(data).all() or np.any(se < 0) or np.any(y != y[:, :1]):
        raise ValueError("Inconsistent records")
    lo, hi = v - CRITICAL * se, v + CRITICAL * se
    error = v-y
    def rate(mask):
        # MC SE for the mean of independent stratum rates, conditional on the fixed grid.
        p = mask.mean(axis=1)
        mcse = np.sqrt(np.sum(p * (1-p) / (mask.shape[1]-1))) / len(p)
        return dict(count=int(mask.sum()), fraction=float(mask.mean()), mcse=float(mcse))
    return dict(batches=v.size, truth_mean=float(y.mean()), bias=float(error.mean()),
                rmse=float(np.sqrt(np.mean(error**2))), plugin_bias=float((plugin-y).mean()),
                mean_width=float((hi-lo).mean()), mean_se=float(se.mean()),
                coverage=rate((lo <= y) & (y <= hi)), includes_zero=rate((lo <= 0) & (hi >= 0)),
                upper_negative=rate(hi < 0), lower_positive=rate(lo > 0),
                estimate_negative=rate(v < 0), zero_se=rate(se == 0))


def score(cells, n):
    """cells maps kHz to an equal number of complete batches. No pooling of windows."""
    keys = list(cells)
    expected = ["physical/V9"]
    for label in (("physical", "null") if n == 2 else ("physical", "weak", "zero")):
        expected += [f"{label}/{kind}{a}" for a in STARTS[1:] for kind in ("V", "D")]
    if (len(keys) != 5 or len({len(v) for v in cells.values()}) != 1
            or len(cells[keys[0]]) < 2 or any(set(row) != set(expected) for rows in cells.values() for row in rows)):
        raise ValueError("Incomplete spin grid")
    pooled, separate = {}, {d: {} for d in keys}
    for k in expected:
        data = np.asarray([[row[k] for row in cells[d]] for d in keys])
        pooled[k] = _metrics(data)
        for i, d in enumerate(keys):
            separate[d][k] = _metrics(data[i:i+1])
    targets = (["physical/D21", "physical/D45", "physical/V45", "weak/V45", "weak/D45"]
               if n == 4 else ["null/D21", "null/D45"])
    checks = {k: .93 <= pooled[k]["coverage"]["fraction"] <= .97 for k in targets}
    if n == 2:
        for k in targets:
            checks[k + "_false_decline"] = pooled[k]["upper_negative"]["fraction"] <= .05
    else:
        # A true zero is a boundary diagnostic, separate from the positive-signal verdict.
        boundary = pooled["zero/V45"]
        checks_boundary = (.93 <= boundary["coverage"]["fraction"] <= .97
                           and boundary["lower_positive"]["fraction"] <= .05)
    result = dict(pooled=pooled, by_kHz=separate, checks=checks, passed=all(checks.values()))
    if n == 4:
        result["zero_boundary_passed"] = checks_boundary
    return result
