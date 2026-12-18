# SPDX-License-Identifier: MIT
"""Score the stamped predictions at 6042523. OpenAI Codex, 2026-12-18.

Reconstruct the predicted series from the fixed numerical record, never
from target-window variances. Propagate both detunings in two bases.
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
from forecast_check import coefficients
import paired
import windows

LOCK = ROOT/'notes/2026-12-18-forecast-lock.md'
LOCK_SHA = '4d507219496868c9da914e2669144dc35c99fa7709aa950d1a61495e9938e612'
RECORD = ROOT/'results/forecast/predictions.json'


def frozen():
    if sha256(LOCK.read_bytes()).hexdigest() != LOCK_SHA:
        raise ValueError('Different prediction note')
    manifest = LOCK.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
            raise ValueError(f'Prediction input differs: {name}')
    cfg, _ = forecast.inputs()
    record = json.loads(RECORD.read_bytes())
    if cfg != record['settings'] or cfg['cutoff_rate'] != [
            [c['cutoff'], c['rate']] for c in record['cases']]:
        raise ValueError('Different prediction settings')
    return cfg, record['cases']


def confusion(d, proxy, band):
    """Actual rows, forecast columns, in negative, near-tie, positive order."""
    y = paired.classes(d, band)+1
    z = paired.classes(proxy, band)+1
    if y.ndim != 1 or y.shape != z.shape or not len(y):
        raise ValueError('Need two equal nonempty vectors')
    table = np.bincount(3*y+z, minlength=9).reshape(3, 3)
    tp = int(table[2, 2])
    fp, fn = int(table[:2, 2].sum()), int(table[2, :2].sum())
    return dict(matrix=table.tolist(), hits=tp, false_alarms=fp, misses=fn,
                precision=tp/(tp+fp) if tp+fp else None,
                recall=tp/(tp+fn) if tp+fn else None)


def measures(p, v, baseline):
    spread = v.std()
    if not (np.isfinite(spread) and spread > 0 and p.std() > 0 and p.shape == v.shape):
        raise ValueError('Need finite, nonconstant and conforming series')
    return dict(predicted=float(p.std()), target=float(spread),
                relative_error=float(p.std()/spread-1), baseline=float(baseline),
                baseline_error=float(baseline/spread-1),
                pearson=float(np.corrcoef(p, v)[0, 1]),
                centered_relative_rms=float((v-p).std()/spread))


def traces(cfg, cutoff, rate, model):
    """Reference signal in a real basis and independent complex propagation."""
    x = 1+np.arange(rate*cfg['reference'])/rate
    p, _ = windows.clos_ed._thermal_weights(1, cutoff, model['nbar'])
    real, other = [], []
    for det in cfg['detuning_MHz']:
        real.append(paired.real_trace(cutoff, det, x))
        h = windows.clos_ed.hamiltonian(1, cutoff, model['w'], model['eta1'], model['Om'], det)
        other.append(windows.propagate(h, p, x/model['Om']))
    if any(not np.all(np.abs(z) <= 1+cfg['replay_tolerance']) for z in real+other):
        raise ValueError('Invalid spin expectation')
    return real, other


def evaluate(cfg, case, model):
    cutoff, rate = case['cutoff'], case['rate']
    band, tol = cfg['tie_band_sd'], cfg['replay_tolerance']
    real, other = traces(cfg, cutoff, rate, model)
    ref = np.array([s.std(ddof=1) for s in real+other]).reshape(2, 2)
    ref_error = float(np.max(abs(ref-case['reference_sd'])))
    if not ref_error < tol or not np.all(ref[:, 1]-ref[:, 0] < -band):
        raise ValueError('Reference mismatch')
    rows = []
    for length, row in zip(cfg['lengths'], case['predictions'], strict=True):
        u = forecast.starts(cfg, length)
        if length != row['length'] or row['start_first_last'] != [u[0], u[-1]]:
            raise ValueError('Unexpected prediction interval')
        terms = row['terms']
        transferred = [complex(*t['coefficient']) for t in terms]
        coef_error = float(np.max(abs(coefficients(cutoff, rate, length)-transferred)))
        if not coef_error < cfg['coefficient_tolerance']:
            raise ValueError('Independent coefficient mismatch')
        p, proxy = forecast.series(cfg, case['reference_sd'], length, terms)
        if not abs(p.std()-row['spread']) < cfg['coefficient_tolerance']:
            raise ValueError('Prediction spread mismatch')
        # Each u is a period number. The stored traces start at period 1.
        direct = np.array([[s[i:i+length*rate].std(ddof=1) for i in (u-1)*rate]
                           for s in real])
        d = direct[1]-direct[0]
        replay = paired.pair_sd(other, rate, length)[u-1]
        errors = np.max(abs(replay-np.vstack([direct, d]).T), axis=0)
        if not np.all(errors < tol):
            raise ValueError('Time-domain disagreement')
        np.testing.assert_array_equal(paired.classes(d, band), paired.classes(replay[:, 2], band))
        labels = confusion(d, proxy, band)
        if np.sum(labels['matrix'], axis=0).tolist() != row['counts_negative_tie_positive']:
            raise ValueError('Prediction counts mismatch')
        scores = measures(p, direct[1]**2-direct[0]**2, row['inverse_length'])
        rows.append(dict(length=length, count=len(u), scores=scores, classes=labels,
                         max_error_zero_positive_difference=errors.tolist(),
                         max_coefficient_error=coef_error))
    a = np.array([row['scores']['relative_error'] for row in rows])
    b = np.array([row['scores']['baseline_error'] for row in rows])
    changes = {key: np.sign(np.diff([r['scores'][key] for r in rows])).astype(int).tolist()
               for key in ('predicted', 'target')}
    return dict(cutoff=cutoff, rate=rate, max_reference_error=ref_error,
                all_within_limit=bool(np.all(abs(a) <= cfg['relative_error_limit'])),
                mean_absolute_relative_error=float(np.mean(abs(a))),
                baseline_mean_absolute_relative_error=float(np.mean(abs(b))),
                spread_directions=changes, lengths=rows)


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, prior = frozen()
    model = json.loads((ROOT/'numerics/params/fig2_N1_dense.json').read_bytes())
    cases = [evaluate(cfg, case, model) for case in prior]
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                prediction_commit='6042523', note_sha256=LOCK_SHA,
                predictions_sha256=sha256(RECORD.read_bytes()).hexdigest(),
                scripts={p.name: sha256(p.read_bytes()).hexdigest()
                         for p in (SCRIPT, SCRIPT.with_name('forecast_check.py'))},
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
