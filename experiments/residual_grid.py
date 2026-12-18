# SPDX-License-Identifier: MIT
"""Retrospective subtraction of centered variance terms on the 60-period grid.

Only the named difference terms change. This algebraic check leaves the
Hamiltonian and all signal lines intact. OpenAI Codex, 2026-12-18.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

SCRIPT = Path(__file__).resolve()
sys.path.insert(0, str(SCRIPT.parent))
import phase
import spectral
import spectral_check

PRIOR = phase.ROOT/'results/reversal/run.json'
PRIOR_SHA = '545e62795c169c111a790060aae6820804a16b2cbb62e30391bc085553b9686b'
PAIRS = [(1, 2), (3, 4), (5, 6), (7, 8)]
LENGTH = 60


def indices(pairs):
    lookup = {tuple(pair): j for j, pair in enumerate(pairs)}
    return [lookup[p] for p in PAIRS]


def direct_terms(cutoff, rate):
    """Independent Laguerre lines and sampled complex covariances."""
    f, c, pairs = spectral_check.lines(cutoff, .70)
    sel = indices(pairs)
    n = rate*LENGTH
    samples = c[sel]*np.exp(2j*np.pi*np.outer(np.arange(n)/rate, f[sel]))
    samples -= samples.mean(axis=0)
    return f[sel[:3]]-f[sel[3]], 4*(samples[:, :3].T @ samples[:, 3].conj())/(n-1)


def subtract(sd, term):
    variance = sd[1]**2-term
    if not np.all(np.isfinite(variance) & (variance >= 0)):
        raise ValueError('Invalid variance after subtraction')
    return np.sqrt(variance)-sd[0]


def summarize(x, full, changed, band):
    """Half-open grid for counts. Check the last complete start separately."""
    truth, positive = full[:-1] > band, changed[:-1] > band
    survivors = [int(positive[i:j+1].sum()) for i, j in phase.runs(truth)]
    runs = []
    for i, j in phase.runs(positive):
        k = i+np.argmax(changed[i:j+1])
        runs.append(dict(first=float(x[i]), last=float(x[j]), samples=int(j-i+1),
                         surviving=int(truth[i:j+1].sum()), peak_start=float(x[k]),
                         peak_d=float(changed[k]), original_d=float(full[k])))
    return dict(by_interval=survivors, surviving=sum(survivors),
                intervals_hit=int(np.count_nonzero(survivors)),
                new=int(np.sum(positive & ~truth)), runs=runs, endpoint_d=float(changed[-1]),
                closest_to_band=float(np.min(abs(changed-band))))


def evaluate(cfg, rate, cutoff, signals, prior, drive):
    q, band = max(cfg['start_divisions']), cfg['band']
    real, other, spectra = signals
    sd = np.array([phase.sliding(z, q, rate, LENGTH) for z in real])
    second = np.array([phase.sliding(z, q, rate, LENGTH, reverse=True) for z in other])
    full = sd[1]-sd[0]
    x = cfg['first_start']+np.arange(len(full))/q
    known, = (r for r in prior['lengths'] if r['length'] == LENGTH)
    if known['total'] != len(x)-1 or full[-1] > band:
        raise ValueError('Different start domain')
    runs = [(x[i], x[j], int(j-i+1)) for i, j in phase.runs(full > band)]
    if runs != [(r['first'], r['last'], r['samples']) for r in known['intervals']]:
        raise ValueError('Original grid intervals changed')
    plus = spectra[1][0]
    idx = indices(plus.indices)
    f, c = spectral.sinusoid(plus, np.array(idx[:3]), idx[3], 'difference', rate, LENGTH)
    g, b = direct_terms(cutoff, rate)
    terms = (c*np.exp(2j*np.pi*np.outer(x, f))).real
    theta = 2*np.pi*np.outer(x, g)
    direct = b.real*np.cos(theta)-b.imag*np.sin(theta)
    out = dict(cutoff=cutoff, rate=rate, total=len(x)-1, original=[n for _, _, n in runs],
               original_endpoint=float(full[-1]), frequency_kHz=(1000*drive*f).tolist())
    errors = [np.max(abs(sd-second)), np.max(abs(terms-direct))]
    np.testing.assert_array_equal(full > band, second[1]-second[0] > band)
    for count, name in [(1, 'without_29'), (3, 'without_three')]:
        changed = subtract(sd, terms[:, :count].sum(axis=1))
        replay = subtract(second, direct[:, :count].sum(axis=1))
        errors.append(np.max(abs(changed-replay)))
        np.testing.assert_array_equal(changed > band, replay > band)
        out[name] = summarize(x, full, changed, band)
    if not np.all(np.array(errors) < cfg['tolerance']):
        raise ValueError('Independent grid disagreement')
    return out | dict(max_abs_error=float(max(errors)))


def report():
    start, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    cfg, model, _ = phase.inputs()
    data = PRIOR.read_bytes()
    if sha256(data).hexdigest() != PRIOR_SHA or json.loads(data)['settings'] != cfg:
        raise ValueError('Different reversal record or phase settings')
    cases = []
    for cutoff in cfg['cutoffs']:
        signals = phase.propagate(cfg, model, cutoff)
        for prior in json.loads(data)['cases']:
            if prior['cutoff'] == cutoff:
                cases.append(evaluate(cfg, prior['rate'], cutoff, signals, prior, model['Om']))
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock, retrospective=True,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(), reversal_sha256=PRIOR_SHA,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                length=LENGTH, start_divisions=max(cfg['start_divisions']), band=cfg['band'],
                pairs_with_last=PAIRS, cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
