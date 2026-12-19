# SPDX-License-Identifier: MIT
"""Reconstruct the population coordinate and audit the Fig. 4 extrapolation.

Read only the hash-checked July sweeps and summaries. No Hamiltonians or
measurements are adjusted. OpenAI Codex, 2026-12-18, for human review.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from deff_history import JULY17, PIN, checked, dimension, sweep

ROUND = 0.0005
EPS = 1e-10
TOL = 1e-6
COLUMNS = [
    'MHz', 'previous', 'last', 'center', 'half_width',
    'secant_center_error', 'secant_width_error', 'constrained_center_error',
    'constrained_width_error', 'ordinary_center_error', 'ordinary_width_error',
    'min_radius_positive', 'min_radius_signed', 'min_radius_constrained',
]


def fraction(q, c, power=.5, limit=None):
    """Geometric product for weights p**power, normalized through limit or infinity."""
    q = np.asarray(q, dtype=float)
    if c < 0 or power <= 0 or np.any((q < 0) | (q >= 1)):
        raise ValueError('Invalid cutoff, exponent or occupation ratio')
    if limit is not None and limit < c:
        raise ValueError('Reference cutoff below retained cutoff')
    h = np.prod(1-q**((c+1)*power))
    if limit is not None:
        h /= np.prod(1-q**((limit+1)*power))
    return float(h)


def sequential(q, c):
    """Sum sqrt(p) in binary64, last mode fastest. One leading slice in memory."""
    q = np.asarray(q, dtype=float)
    powers = q[:, None]**(np.arange(c+1)*.5)
    prefix = np.prod(np.sqrt(1-q))
    total = 0.
    for a in powers[0]:
        terms = np.array([prefix*a])
        for p in powers[1:]:
            terms = np.multiply.outer(terms, p).ravel()
        # Adding the carry to the first element preserves summation order.
        terms[0] += total
        np.cumsum(terms, out=terms)
        total = terms[-1]
    return float(total)


def factor(previous, last):
    if not 0 <= previous < last < 1:
        raise ValueError('Need increasing fractions below unity')
    return (1-last)/(2*(last-previous))


def inverse_radii(u, v, center, width, f):
    """Minimum common input radius for simultaneous agreement with C and W.

    u and v are the previous and final printed values. The absolute bar
    permits two signs for the shift. A nonnegative-slope fit has a separate
    branch for a decreasing pair. See the note for the inverse maps.
    """
    if np.any(width < 0) or f <= 0:
        raise ValueError('Negative half-width or nonpositive factor')
    a = 2*width

    def radius(last, previous):
        return np.maximum(abs(v-last), abs(u-previous))

    direct = radius(center-a, center-a-a/f)
    reverse = radius(center+a, center+a+a/f)
    flat_fit = radius(center-a, center-a+4*a)
    return direct, np.minimum(direct, reverse), np.minimum(direct, flat_fit)


def audit(freq, u, v, center, width, f, ordinary_f):
    """Calculate all three predictions without using the observed center or bar."""
    delta = v-u
    secant = f*delta
    constrained = np.where(delta >= 0, secant, -delta/4)
    ordinary = ordinary_f*delta
    models = dict(secant=secant, constrained=constrained, ordinary=ordinary)
    errors, scores = [], {}
    for key, shift in models.items():
        dc = v+shift-center
        dw = abs(shift)/2-width
        errors.extend([dc, dw])
        scores[key] = dict(center_max_abs=float(max(abs(dc))), width_max_abs=float(max(abs(dw))),
                           center_rms=float(np.sqrt(np.mean(dc**2))),
                           width_rms=float(np.sqrt(np.mean(dw**2))),
                           joint_hits=int(sum((abs(dc) <= TOL) & (abs(dw) <= TOL))))
    radii = inverse_radii(u, v, center, width, f)
    bounds = {key: int(sum(x <= ROUND+EPS)) for key, x in
              zip(('positive', 'signed', 'constrained'), radii, strict=True)}
    # Marginal bounds over the full input rectangle. A possible pair must
    # additionally pass the inverse test with the SAME two input values.
    center_radius = (1+2*f)*ROUND
    lo = f*np.maximum(0, abs(delta)-2*ROUND)/2
    hi = f*(abs(delta)+2*ROUND)/2
    a = np.column_stack((freq, u, v, center, width, *errors, *radii))
    return dict(count=len(a), scores=scores, joint_with_rounding=bounds,
                secant_center_radius=center_radius,
                marginal_centers=int(sum(abs(errors[0]) <= center_radius+EPS)),
                marginal_widths=int(sum((width >= lo-EPS) & (width <= hi+EPS))),
                rows=a.tolist())


def endpoints(raw, table, column=4):
    c = int(max(raw[:, 0]))
    def at(k):
        a = raw[raw[:, 0] == k]
        a = a[np.argsort(a[:, column])]
        np.testing.assert_allclose(a[:, column], table[:, 2], atol=1e-12, rtol=0)
        return a[:, 1]
    u, v = at(c-1), at(c)
    np.testing.assert_allclose(v, table[:, 3]-table[:, 4], atol=1e-12, rtol=0)
    np.testing.assert_array_equal(table[:, 1], table[0, 1])
    return c, u, v


def unrounded(raw, table, c, f):
    """Test reconstructed pre-rounding endpoints where both dense solves fit."""
    freq = table[:, 2]
    settings = raw[0]
    u, v = [dimension(k, freq, settings[3], settings[5], settings[6:-1])
            for k in (c-1, c)]
    _, printed_u, printed_v = endpoints(raw, table)
    np.testing.assert_array_equal(np.round([u, v], 3), [printed_u, printed_v])
    shift = f*(v-u)
    dc = v+shift-table[:, 3]
    dw = abs(shift)/2-table[:, 4]/2
    return dict(columns=['MHz', 'previous', 'last', 'center_error', 'width_error'],
                rows=np.column_stack((freq, u, v, dc, dw)).tolist(),
                joint_hits=int(sum((abs(dc) <= TOL) & (abs(dw) <= TOL))))


def series(raw, table, eth, eth_table):
    n = int(raw[0, 2])
    c, u, v = endpoints(raw, table)
    ec, _, _ = endpoints(eth, eth_table, 6)
    nb = raw[0, 6:-1]
    np.testing.assert_array_equal(eth[:, 8:-1], np.tile(nb, (len(eth), 1)))
    q = nb/(1+nb)
    limit = 50 if n == 5 else 100
    denom = sequential(q, limit)
    previous, last, control = [sequential(q, k)/denom for k in (c-1, c, ec)]
    pu, pv = [fraction(q, k, power=1) for k in (c-1, c)]
    f = factor(previous, last)
    ordinary_f = factor(pu, pv)
    out = audit(table[:, 2], u, v, table[:, 3], table[:, 4]/2, f, ordinary_f)
    if n <= 2:
        out['unrounded_replay'] = unrounded(raw, table, c, f)
    return dict(N=n, cutoff=c, nbar=nb.tolist(), limit=limit,
                observed=float(table[0, 1]), previous=previous, last=last,
                population_error=last-float(table[0, 1]),
                half_infinite=fraction(q, c), half_finite=fraction(q, c, limit=limit),
                ordinary_previous=pu, ordinary_last=pv,
                ordinary_finite_100=fraction(q, c, power=1, limit=100),
                count_exponent=fraction(q, c-1, limit=limit),
                nearby_limits={str(k): fraction(q, c, limit=k)
                               for k in (limit-1, limit, limit+1)},
                eth_control=dict(count=len(eth_table), cutoff=ec, predicted=control,
                                 observed=float(eth_table[0, 1])),
                factor=f, ordinary_factor=ordinary_f, **out)


def report(src):
    # Reuse the pinned text digests and numeric-only Mathematica parser.
    # This import needs PyMuPDF in the external analysis environment only.
    from fig3_legacy_links import JULY, SWEEPS, TABLES, summary
    d4 = TABLES['SummaryDeffVsDet_AllIons_fig4.dat']
    de = TABLES['SummaryETHVsDet_AllIons_fi3and4.dat']
    t4 = summary(checked(src/'DP num res_fig_4_2015_07_17'/'SummaryDeffVsDetAllIons.dat', d4))
    te = summary(checked(src/JULY/'SummaryETHVsDet_AllIons_fi3and4.dat', de))
    data = []
    for n, (t, e, h, k) in enumerate(zip(t4, te, JULY17, SWEEPS, strict=True), 1):
        eth = np.loadtxt(checked(src/JULY/f'exp_ETH_N_{n}.dat', k), skiprows=1)
        data.append(series(sweep(src, n, h), t, eth, e))
    return dict(source_revision=PIN, fig4_sha256_lf=[d4, *JULY17], eth_sha256_lf=[de, *SWEEPS],
                rounding_radius=ROUND, interval_tolerance=EPS, match_tolerance=TOL,
                columns=COLUMNS, series=data)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    clock = time.perf_counter()
    result = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    result.update(report(args.dynamics_checkout/'legacy'/'clos 2016 prl'))
    result['elapsed_s'] = time.perf_counter()-clock
    print(json.dumps(result, indent=2, allow_nan=False))
