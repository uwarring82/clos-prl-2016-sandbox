# SPDX-License-Identifier: MIT
"""Independent real quadrature replay of 60e6f6f. OpenAI Codex, 2026-12-18.

Use Laguerre matrix elements and directly sampled sine and cosine products.
Run python -I experiments/spectral_check.py from the repository root.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln

SCRIPT = Path(__file__).resolve()
RUN = SCRIPT.parents[1]/'results/spectral/run.json'


def lines(cutoff, detuning):
    """Real oscillator displacement and spin-down projector in the energy basis."""
    n = cutoff+1
    i, j = np.indices((n, n))
    lo, hi = np.minimum(i, j), np.maximum(i, j)
    norm = np.exp((gammaln(lo+1)-gammaln(hi+1)-.54**2)/2)
    disp = norm*np.where(i >= j, .54, -.54)**(hi-lo)*eval_genlaguerre(lo, hi-lo, .54**2)
    h = np.diag(.724*np.tile(np.arange(n), 2)+np.repeat([detuning/2, -detuning/2], n))
    h[:n, n:], h[n:, :n] = .365*disp, .365*disp.T
    energies, v = eigh(h, driver='evd')
    weights = (4/9)**np.arange(n)
    rho = (v[:n].T*(weights/weights.sum())) @ v[:n]
    i, j = np.triu_indices(2*n, 1)
    f = (energies[j]-energies[i])/.73
    c = (-2*rho*(v[n:].T @ v[n:]))[i, j]
    order = np.lexsort((j, i, f, -abs(c)))
    tail = np.cumsum(2*abs(c[order[::-1]]))
    keep = order[:np.count_nonzero(tail > 1e-10)]
    return f[keep], c[keep], np.column_stack((i[keep], j[keep]))


def quadrature(spectrum, detuning, rate, length, centers):
    """Even and odd functions about the sample center have zero cross product."""
    f, c, pairs = spectrum
    n = rate*length
    phase = np.outer(2*np.pi*(np.arange(n)-(n-1)/2)/rate, f)
    cosine, sine = np.cos(phase), np.sin(phase)
    cosine -= cosine.mean(axis=0)
    even, odd = cosine.T @ cosine, sine.T @ sine
    scale = (4 if detuning else -4)*np.outer(c, c)/(n-1)
    beat, harmonic = scale*(even+odd), scale*(even-odd)
    constant = np.trace(beat)/2
    np.fill_diagonal(beat, 0)
    phi = np.outer(2*np.pi*centers, f)
    u, w = np.cos(phi), np.sin(phi)
    # Symmetric products include both orders of each off-diagonal pair.
    beats = ((u @ beat)*u+(w @ beat)*w).sum(axis=1)/2
    sums = ((u @ harmonic)*u-(w @ harmonic)*w).sum(axis=1)/2
    harmonic[np.diag_indices(len(f))] *= .5
    candidates = []
    for kind, matrix, sign in [('difference', beat, -1), ('sum', harmonic, 1)]:
        a, b = np.triu_indices(len(f), int(sign < 0))
        values = matrix[a, b]
        for k in np.argsort(-abs(values), kind='stable')[:5]:
            i, j = a[k], b[k]
            freq = f[i]+sign*f[j]
            term = values[k]*np.cos(2*np.pi*freq*centers)
            # Shift the coefficient from the sample center back to the start.
            coef = values[k]*np.exp(1j*np.pi*freq*(n-1)/rate)
            candidates.append((abs(values[k]), detuning, kind, i, j, pairs[[i, j]].tolist(),
                               f[[i, j]], freq, coef, term))
    return constant, beats, sums, candidates


def compare(case, cutoff, rate):
    if (case['cutoff'], case['rate']) != (cutoff, rate):
        raise ValueError('Different numerical settings')
    spectra = {d: lines(cutoff, d) for d in (0., .7)}
    centers = np.arange(1, 3026)+(48*rate-1)/(2*rate)
    errors = []
    for idx, (length, record) in enumerate(zip((12, 48), case['comparisons'], strict=True)):
        if record['length'] != length:
            raise ValueError('Unexpected window length')
        a, b = [quadrature(spec, d, rate, length, centers) for d, spec in spectra.items()]
        beat, harmonic = a[1]+b[1], a[2]+b[2]
        total = a[0]+b[0]+beat+harmonic
        centered = total-total.mean()

        def share(term):
            return np.dot(term-term.mean(), centered)/np.dot(centered, centered)

        ref = record['aligned']
        expected = [ref[k] for k in ('mean_V', 'spread_V', 'spread_B', 'spread_S', 'share_B', 'share_S')]
        actual = [total.mean(), total.std(), beat.std(), harmonic.std(), share(beat), share(harmonic)]
        aggregate = np.max(abs(np.subtract(actual, expected)))
        top = sorted(a[3]+b[3], key=lambda row: (-row[0], *row[1:5]))[:5]
        for candidate, index in zip(top, record['ranking'], strict=True):
            mag, d, kind, _, _, pairs, gaps, freq, coef, term = candidate
            saved = case['terms'][index]
            window = saved['windows'][idx]
            if ((d, kind, pairs, length) != (saved['detuning_MHz'], saved['kind'],
                                            saved['transitions'], window['length'])):
                raise ValueError('Different ranked transition or window')
            errors.append([np.max(abs(gaps-saved['gaps'])), abs(freq-saved['frequency']),
                           abs(mag-window['amplitude']), abs(coef-complex(*window['signed_coefficient'])),
                           abs(share(term)-window['share']), aggregate])
    worst = np.max(errors, axis=0)
    if not np.all(worst < 1e-8):
        raise ValueError(f'Quadrature replay mismatch at cutoff {cutoff}, rate {rate}: {worst}')
    names = ('gap', 'frequency', 'amplitude', 'coefficient', 'share', 'aggregate')
    return dict(cutoff=cutoff, rate=rate, ranks_checked=len(errors),
                max_abs_error=dict(zip(names, worst, strict=True)))


if __name__ == '__main__':
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    data = RUN.read_bytes()
    settings = [(30, 64), (30, 128), (40, 64)]
    checks = [compare(row, c, r) for row, (c, r) in zip(json.loads(data)['cases'], settings, strict=True)]
    report = dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                  script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(), run_sha256=sha256(data).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  tolerance=1e-8, cases=checks)
    print(json.dumps(report, indent=2, allow_nan=False))
