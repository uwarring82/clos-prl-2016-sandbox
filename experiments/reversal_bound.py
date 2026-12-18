# SPDX-License-Identifier: MIT
"""Continuous-start checks for the frozen coefficients and two SD substitutions.

Use the same finite-cadence spectra and numerical guard as the start-phase
study. OpenAI Codex, 2026-12-18.
"""
import numpy as np

from phase_bound import bracket, derivatives
from spectral import components


def proxy_plus(starts, reference_sd, terms):
    """Evaluate the frozen positive-detuning SD at arbitrary window starts."""
    p = sum((complex(*t['coefficient'])*np.exp(2j*np.pi*t['frequency']*starts)).real
            for t in terms)
    v = reference_sd[1]**2+p
    if not np.all(np.isfinite(v) & (v >= 0)):
        raise ValueError('Unphysical predicted variance')
    return np.sqrt(v)


def _envelope(reference_sd, terms):
    # Each variance term is Re(C exp(i omega u)), with no extra factor of two.
    # The triangle bounds hold for every real start, even outside the trace.
    zero, plus = reference_sd
    mass, first, second = [sum(abs(complex(*t['coefficient']))*
                               abs(2*np.pi*t['frequency'])**k for t in terms)
                           for k in range(3)]
    floor = plus**2-mass
    if not np.all(np.isfinite([zero, plus, floor, first, second])) or min(zero, plus, floor) <= 0:
        raise ValueError('Need a positive lower bound on the predicted variance')
    bound = second/(2*np.sqrt(floor))+first**2/(4*floor**1.5)
    return dict(sum_amplitudes=float(mass), triangle_upper=float(np.sqrt(plus**2+mass)-zero),
                variance_lower=float(floor), variance_first=float(first),
                variance_second=float(second), sd_second=float(bound))


def check(cfg, spectra, rate, length, sd, reference_sd, terms):
    """Bracket each difference on the closed grid. SD rows are zero, plus.

    restore_plus replaces only the positive-detuning SD with the full one.
    restore_zero replaces only the resonant SD. triangle_upper uses the
    frozen numbers directly. max_upper includes the numerical guard.
    """
    q, guard = max(cfg['start_divisions']), cfg['numeric_guard']
    size = q*(cfg['reference']-length)+1
    if (sd.shape != (2, size) or len(spectra) != 2 or not np.all(np.isfinite(sd) & (sd > 0))
            or not terms):
        raise ValueError('Need frozen terms and positive SDs on a complete closed grid')
    n = rate*length
    tail = max(s.omitted for s, _ in spectra)*np.sqrt(n/(n-1))
    if not tail < guard:
        raise ValueError('Tail alone exhausts the midpoint guard')
    info = [derivatives(s, span, rate, length, float(min_sd), 1/q, guard)
            for (s, span), min_sd in zip(spectra, sd.min(axis=1), strict=True)]
    envelope = _envelope(reference_sd, terms)
    x = cfg['first_start']+np.arange(size)/q
    zero = reference_sd[0]

    def full(i, u):
        s, _ = spectra[i]
        return np.sqrt(components(s.f, s.c, u, rate, length).sum(axis=1))

    def predicted(u):
        return proxy_plus(u, reference_sd, terms)

    def bound(d, curvature, midpoint):
        return bracket(x, d, cfg['band'], curvature, guard, cfg['max_halvings'], midpoint)

    pp = predicted(x)
    m = envelope['sd_second']
    proxy = bound(pp-zero, m, lambda u: predicted(u)-zero)
    plus = bound(sd[1]-zero, info[1]['sd_second'], lambda u: full(1, u)-zero)
    resonant = bound(pp-sd[0], m+info[0]['sd_second'], lambda u: predicted(u)-full(0, u))
    # This second envelope allows arbitrary beat phases, but the SD floor
    # for the full resonant trace is only guaranteed on the checked domain.
    resonant['triangle_upper'] = float(np.sqrt(reference_sd[1]**2+envelope['sum_amplitudes'])
                                      -np.sqrt(info[0]['variance_lower']))
    return dict(proxy=proxy | envelope, restore_plus=plus, restore_zero=resonant,
                derivative_bounds=info, midpoint_tail_bound=float(tail))
