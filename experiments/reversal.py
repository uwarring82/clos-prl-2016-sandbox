# SPDX-License-Identifier: MIT
"""Retrospective test of the frozen three-beat proxy on the phase scan.

Read the stamped coefficients from 6042523. The intervals at 1e99e54
are already known. No fitting or coefficient transfer takes place here.
OpenAI Codex, 2026-12-18, for human review.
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
ROOT = SCRIPT.parents[1]
sys.path.insert(0, str(SCRIPT.parent))
import forecast
import forecast_score as fs
import phase
import reversal_bound as rb

PHASE = ROOT/'results/phase/run.json'
PHASE_SHA = 'ba0d97e32865d96ffa50129b555466fa9a05468606b661b899de58471d448cb7'


def series(sd, reference_sd, proxy_plus):
    """Four contrasts. Restore only the named detuning in each hybrid."""
    zero, plus = sd
    if (zero.shape != plus.shape or plus.shape != proxy_plus.shape or zero.ndim != 1
            or not len(zero) or not np.all(np.isfinite([zero, plus, proxy_plus]))):
        raise ValueError('Need equal, finite, nonempty SD vectors')
    return dict(proxy=proxy_plus-reference_sd[0], restore_plus=plus-reference_sd[0],
                restore_zero=proxy_plus-zero, full=plus-zero)


def interval_summary(x, curves, band):
    """Inclusive runs on the closed grid. A hit requires shared positive starts."""
    true = curves['full'] > band
    rows = []
    for i, j in phase.runs(true):
        sl = slice(i, j+1)
        k = i+np.argmax(curves['full'][sl])
        peak = {key: float(d[k]) for key, d in curves.items()}
        rows.append(dict(first=float(x[i]), last=float(x[j]), samples=int(j-i+1),
                         peak_start=float(x[k]), peak=peak,
                         hits={key: int((d[sl] > band).sum()) for key, d in curves.items()}))
    return rows


def corrections(curves, band):
    """Summarize signed corrections at true positive starts on the rate grid."""
    d = curves['full']
    pos = d > band
    if not np.any(pos):
        return None
    p, z = (curves[name][pos] for name in ('restore_plus', 'restore_zero'))
    base = curves['proxy'][pos]
    delta = p-base, z-base
    np.testing.assert_allclose(base+delta[0]+delta[1], d[pos], rtol=0, atol=1e-14)
    stats = {}
    for key, v in zip(('plus', 'zero'), delta, strict=True):
        stats[key] = dict(min=float(v.min()), mean=float(v.mean()), max=float(v.max()),
                          above_zero=int((v > 0).sum()))
    # Rows indicate a hit with the +0.70 MHz SD restored, columns with zero restored.
    stats['single_repair_hits'] = np.bincount(
        2*(p > band)+(z > band), minlength=4).reshape(2, 2).tolist()
    return stats


def performance(x, d, true, band, trim, intervals, name):
    """Separate equal-weight half-open grids from extrema and run checks."""
    matched = slice(trim, len(x)-1-trim)
    alarms = []
    for i, j in phase.runs(d > band):
        alarms.append(dict(first=float(x[i]), last=float(x[j]), samples=int(j-i+1),
                           hits=int((true[i:j+1] > band).sum())))
    return dict(full=fs.confusion(true[:-1], d[:-1], band),
                matched=fs.confusion(true[matched], d[matched], band),
                peak=phase.peak(d, float(x[0]), 1/(x[1]-x[0])), endpoint=float(d[-1]),
                intervals_hit=sum(r['hits'][name] > 0 for r in intervals), alarms=alarms)


def evaluate(cfg, plan, frozen, length, signals, prior, known):
    real, other, spectra = signals
    q, band, rate = max(cfg['start_divisions']), cfg['band'], frozen['rate']
    ref = frozen['reference_sd']
    recomputed = np.array([s[::q//rate].std(ddof=1) for s in real+other]).reshape(2, 2)
    if np.max(abs(recomputed-ref)) >= cfg['tolerance']:
        raise ValueError('Long reference mismatch')
    row, sd = phase.evaluate(cfg, rate, length, real, other, recomputed[0], prior)
    if (row['full']['counts'] != known['full']['counts']
            or row['matched']['counts'] != known['matched']['counts']
            or [(r['first'], r['last']) for r in row['runs']] !=
               [(r['first'], r['last']) for r in known['runs']]):
        raise ValueError('Published reversal intervals changed')
    locked, = (r for r in frozen['predictions'] if r['length'] == length)
    terms = locked['terms']
    x = cfg['first_start']+np.arange(sd.shape[1])/q
    curves = series(sd, ref, rb.proxy_plus(x, ref, terms))
    true = curves['full']
    bounds = rb.check(cfg, spectra, rate, length, sd, ref, terms)
    intervals = interval_summary(x, curves, band)
    trim = q*((max(cfg['lengths'])-length)//2)
    models = {}
    for name in ('proxy', 'restore_plus', 'restore_zero'):
        d = curves[name]
        models[name] = performance(x, d, true, band, trim, intervals, name)
        if bounds[name]['max_upper'] < d.max():
            raise ValueError('Sample exceeds upper bound')

    # The original integer comparison includes its final matched anchor.
    old, = (r for r in prior[1]['lengths'] if r['length'] == length)
    sl = slice(trim, len(x)-trim, q)
    np.testing.assert_array_equal(x[sl], forecast.starts(plan, length))
    proxy = curves['proxy']
    _, original = forecast.series(plan, ref, length, terms)
    np.testing.assert_allclose(proxy[sl], original, rtol=0, atol=1e-13)
    if fs.confusion(true[sl], proxy[sl], band) != old['classes']:
        raise ValueError('Different matched integer scores')

    result = dict(length=length, total=len(x)-1, matched_total=len(x)-1-2*trim,
                  matched_integer_count=len(original), actual_peak=row['grids'][-1]['peak'],
                  actual_endpoint=float(true[-1]), intervals=intervals, models=models,
                  corrections=corrections({k: v[:-1] for k, v in curves.items()}, band),
                  verification=row['verification'], bounds=bounds)
    if length == 60 and [frozen['cutoff'], rate] == cfg['primary']:
        # A retrospective close-up of the first three intervals and the gaps.
        sel = (x >= 119.5) & (x <= 123.25)
        result['detail'] = dict(first=float(x[sel][0]), step=1/q,
                                curves={k: v[sel].tolist() for k, v in curves.items()})
    return result


def report():
    start, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    plan, locked = fs.frozen()
    cfg, model, prior = phase.inputs()
    if sha256(PHASE.read_bytes()).hexdigest() != PHASE_SHA:
        raise ValueError('Different phase scan')
    scan = json.loads(PHASE.read_bytes())
    if (scan['settings'] != cfg or plan['tie_band_sd'] != cfg['band']
            or plan['reference'] != cfg['reference'] or plan['detuning_MHz'] != cfg['detuning_MHz']):
        raise ValueError('Incompatible frozen settings')
    cases = []
    for c in cfg['cutoffs']:
        signals = phase.propagate(cfg, model, c)
        for f in (case for case in locked if case['cutoff'] == c):
            r = f['rate']
            previous, = (a for a in scan['cases'] if (a['cutoff'], a['rate']) == (c, r))
            rows = []
            for length in cfg['lengths']:
                known, = (a for a in previous['lengths'] if a['length'] == length)
                rows.append(evaluate(cfg, plan, f, length, signals, prior[c, r], known))
            cases.append(dict(cutoff=c, rate=r, reference_sd=f['reference_sd'], lengths=rows))
    if [[a['cutoff'], a['rate']] for a in cases] != plan['cutoff_rate']:
        raise ValueError('Missing locked settings')
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock, retrospective=True,
                base='1e99e54', predictions_sha256=sha256(fs.RECORD.read_bytes()).hexdigest(),
                phase_sha256=PHASE_SHA, settings=cfg,
                scripts={p.name: sha256(p.read_bytes()).hexdigest()
                         for p in (SCRIPT, Path(rb.__file__))},
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
