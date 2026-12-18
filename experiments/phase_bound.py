# SPDX-License-Identifier: MIT
"""Between-start bounds for the finite-cadence phase scan, 2d7a7ec.

Conditional on the numerical guard for each SD and their difference.
Time is measured in bare Rabi periods. OpenAI Codex, 2026-12-18.
"""
import numpy as np

import spectral as sp


def derivatives(lines, span, rate, length, min_sd, h, guard):
    """Bound |v'|, |v''| for a sample variance, then |(sqrt(v))''|."""
    if span < np.max(abs(lines.f)) or lines.omitted < 0:
        raise ValueError('Need the full nonnegative frequency span and tail')
    first = second = 0.
    for kind in ('difference', 'sum'):
        # Difference self-pairs are constant. All physical frequencies enter
        # the derivatives without wrapping at the internal sampling rate.
        i, j = np.triu_indices(len(lines.f), int(kind == 'difference'))
        freq, c = sp.sinusoid(lines, i, j, kind, rate, length)
        omega = 2*np.pi*abs(freq)
        first += np.sum(abs(c)*omega)
        second += np.sum(abs(c)*omega**2)
    # The centered kernel is a covariance of unit phasors with magnitude
    # at most one. Bound all ordered products involving a discarded line,
    # including conjugates. The largest angular frequency is 4 pi * span.
    n = rate*length
    tail, retained = lines.omitted, 2*np.sum(abs(lines.c))
    mass = n/(n-1)*tail*(2*retained+tail)
    tail_first, tail_second = mass*(4*np.pi*span), mass*(4*np.pi*span)**2
    first += tail_first
    second += tail_second
    floor = max(0., min_sd-guard)**2-second*h**2/8
    if not np.isfinite(floor) or floor <= 0:
        raise ValueError('Positive lower bound on variance required')
    bound = second/(2*np.sqrt(floor))+first**2/(4*floor**1.5)
    return dict(variance_first=float(first), variance_second=float(second),
                tail_first=float(tail_first), tail_second=float(tail_second),
                variance_lower=float(floor), sd_second=float(bound))


def _above(lo, hi, threshold):
    """Fraction strictly above threshold for each sorted pair of endpoints."""
    p = (hi > threshold).astype(float)
    np.divide(hi-threshold, hi-lo, out=p, where=hi > lo)
    return np.clip(p, 0., 1.)


def _runs(mask):
    return np.flatnonzero(np.diff(np.r_[False, mask, False])).reshape(-1, 2)


def bracket(x, d, band, M, guard, max_halvings, evaluate):
    """Integrate upper/lower chords and refine cells with uncertain topology.

    Detected crossings count changes between opposite definite signs.
    Unresolved cells are possible crossing locations, with no claimed
    upper bound on the number of roots within them. Extra runs count
    increases over the original grid, using sampled values at new nodes.
    """
    if (len(x) < 2 or d.shape != x.shape or not np.all(np.diff(x) > 0)
            or not np.all(np.isfinite(d)) or min(M, guard, max_halvings) < 0):
        raise ValueError('Need increasing starts and finite differences')
    initial = len(x)
    initial_error = float(guard+M*np.max(np.diff(x))**2/8)
    sampled = x[d > band]
    original = len(_runs(d > band))
    for depth in range(max_halvings+1):
        h = np.diff(x)
        err = guard+M*h**2/8
        lo = np.minimum(d[:-1], d[1:])
        hi = np.maximum(d[:-1], d[1:])
        # Every derivative differs from the true secant by at most M*h/2.
        mono = hi-lo > M*h**2/2+2*guard
        safe = np.where(mono, guard, err)
        positive = lo > band+safe
        negative = hi <= band-safe
        crossing = mono & (lo <= band-guard) & (hi > band+guard)
        unknown = np.flatnonzero(~(positive | negative | crossing))
        if not len(unknown) or depth == max_halvings:
            break
        mid = x[unknown]+h[unknown]/2
        y = evaluate(mid)
        if y.shape != mid.shape or not np.all(np.isfinite(y)):
            raise ValueError('Invalid midpoint differences')
        x = np.insert(x, unknown+1, mid)
        d = np.insert(d, unknown+1, y)

    # For monotone crossings, the endpoints bound the maximum, but the
    # chord still requires the full interpolation allowance for duration.
    lower = np.where(positive, 1., _above(lo, hi, band+err))
    upper = np.where(negative, 0., _above(lo, hi, band-err))
    signs = d[(d > band+guard) | (d <= band-guard)] > band
    runs = _runs(d > band)
    extra = [float(x[i]) for i, j in runs
             if not np.any((sampled >= x[i]) & (sampled <= x[j-1]))]
    return dict(guard=guard, M=M, initial_error=initial_error,
                max_upper=float(np.max(hi+safe)),
                fraction_lower=float(np.sum(h*lower)/(x[-1]-x[0])),
                fraction_upper=float(np.sum(h*upper)/(x[-1]-x[0])),
                sampled_runs=original, refined_runs=len(runs), extra_runs=len(runs)-original,
                extra_positive_starts=extra, detected_runs=len(_runs(signs)),
                detected_crossings=int(np.count_nonzero(np.diff(signs))),
                unresolved_cells=len(unknown), unresolved_width=float(sum(h[unknown])),
                unresolved_intervals=np.column_stack((x[unknown], x[unknown+1])).tolist(),
                halvings=depth, midpoints=len(x)-initial)


def check(cfg, spectra, rate, length, sd):
    """Return full-domain bounds, using the original closed grid and SDs.

    derivative_bounds follows the supplied detuning order. initial_error and
    max_upper include the guard. The fractions bracket the continuous start
    measure divided by the domain length. SD sampling remains discrete.
    """
    q, guard = max(cfg['start_divisions']), cfg['numeric_guard']
    size = q*(cfg['reference']-length)+1
    if sd.shape != (2, size) or len(spectra) != 2 or not np.all(sd > 0):
        raise ValueError('Expected positive SDs on a complete closed grid')
    # The sample SD is a scaled norm after orthogonal projection away
    # from DC. Thus a sup-norm tail t changes it by at most t*sqrt(n/(n-1)).
    n = rate*length
    omitted = sum(s.omitted for s, _ in spectra)*np.sqrt(n/(n-1))
    if not omitted < guard:
        raise ValueError('Tail alone exhausts the midpoint guard')
    info = [derivatives(s, span, rate, length, float(min_sd), 1/q, guard)
            for (s, span), min_sd in zip(spectra, sd.min(axis=1), strict=True)]

    def midpoint(starts):
        zero, plus = [np.sqrt(sp.components(s.f, s.c, starts, rate, length).sum(axis=1))
                      for s, _ in spectra]
        return plus-zero

    x = cfg['first_start']+np.arange(size)/q
    result = bracket(x, sd[1]-sd[0], cfg['band'], sum(w['sd_second'] for w in info),
                     guard, cfg['max_halvings'], midpoint)
    result.update(derivative_bounds=info, midpoint_tail_bound=float(omitted))
    return result
