# SPDX-License-Identifier: MIT
"""Score the published forecasts at cfb099d on the later block.

Replay the locked predictions before full propagation. The target uses
the original absolute clock for each detuning. OpenAI Codex, 2026-12-18.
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
import transfer as tr
from transfer import phase, fs

LOCK = tr.ROOT/'notes/2026-12-18-transfer-lock.md'
LOCK_SHA = 'ccc32af1fee549d075282e10b4547ceefa62560a66720135f5cbb903c9033c0d'
RECORD = tr.FOLDER/'predictions.json'


def frozen():
    tr.verify(LOCK, LOCK_SHA)
    cfg, selection, prior = tr.inputs()
    record = json.loads(RECORD.read_bytes())
    forecasts = {}
    replay = tr.predictions(cfg, selection, prior, False)
    for (keys, sd, _), row in zip(replay, record['cases'], strict=True):
        if keys != tuple(row[k] for k in ('cutoff', 'rate', 'length', 'k')) or keys in forecasts:
            raise ValueError('Forecast ordering differs')
        result = tr.describe(cfg, sd)
        saved = row['prediction']
        if (result['labels_sha256'] != saved['labels_sha256'] or result['counts'] != saved['counts']
                or [(v['first'], v['last']) for v in result['runs']] !=
                   [(v['first'], v['last']) for v in saved['runs']]):
            raise ValueError(f'Forecast labels or intervals changed at {keys}')
        np.testing.assert_allclose([result['spread'], result['minimum']['d'], result['maximum']['d'],
                                    result['endpoint_d']],
                                   [saved['spread'], saved['minimum']['d'], saved['maximum']['d'],
                                    saved['endpoint_d']], rtol=0, atol=cfg['tolerance'])
        forecasts[keys] = sd
    return cfg, forecasts


def overlap(actual, predicted):
    """Count overlapping positive positions of each true and each predicted run."""
    if actual.ndim != 1 or actual.shape != predicted.shape:
        raise ValueError('Incompatible classification masks')

    def hits(a, b):
        return [int(np.count_nonzero(b[i:j+1])) for i, j in phase.runs(a)]

    a, p = hits(actual, predicted), hits(predicted, actual)
    n = len(a)-a.count(0)
    return dict(hits_per_actual_run=a, hits_per_predicted_run=p, runs_hit=n,
                interval_recall=n/len(a) if a else None, wholly_false_runs=p.count(0))


def score(cfg, d, spread, predicted):
    """All arrays here exclude the separately checked final complete start."""
    band = cfg['band']
    guess = predicted[1]-predicted[0]
    table = fs.confusion(d, guess, band)
    runs = overlap(d > band, guess > band)
    delta = guess-d
    v = predicted[1]**2-predicted[0]**2
    if table['recall'] is None:
        meets = table['false_alarms'] == 0
    else:
        meets = (table['precision'] is not None and table['precision'] >= cfg['min_precision']
                 and table['recall'] >= cfg['min_recall']
                 and runs['interval_recall'] >= cfg['min_interval_recall'])
    return dict(**table, **runs, predicted_fraction=float((guess > band).mean()),
                mean_signed_error=float(delta.mean()), rmse=float(np.sqrt(np.mean(delta**2))),
                max_absolute_error=float(abs(delta).max()),
                spread_relative_error=float(v.std()/spread-1) if spread else None,
                meets_condition=bool(meets))


def decision(lengths):
    if not all(row['meets_condition'] for row in lengths):
        return 'fail'
    if all(row['recall'] is None for row in lengths):
        return 'sensitivity untested'
    return 'pass'


def target(cfg, rate, length, real, other):
    q = cfg['divisions']
    first = np.array([phase.sliding(z, q, rate, length) for z in real])
    second = np.array([phase.sliding(z, q, rate, length, reverse=True) for z in other])
    checks = phase.verify(dict(start_divisions=[q], band=cfg['band'], other_bands=[],
                               tolerance=cfg['tolerance']), rate, length, real, first, second)
    return first, checks


def report():
    start, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    cfg, forecasts = frozen()
    sealed = datetime.now(timezone.utc).isoformat()
    settings, model, _ = phase.inputs()
    lo, hi = cfg['test_block']
    if (cfg['detuning_MHz'] != settings['detuning_MHz'] or cfg['band'] != settings['band']
            or hi-lo != settings['reference'] or cfg['divisions'] != max(settings['start_divisions'])):
        raise ValueError('Mismatch with the earlier clock or detunings')
    cases = []
    for c in sorted({c for c, _ in cfg['cutoff_rate']}):
        real, other, _ = phase.propagate(settings | {'first_start': lo}, model, c)
        for cutoff, rate in cfg['cutoff_rate']:
            if c != cutoff:
                continue
            rows = []
            for length in cfg['lengths']:
                sd, checks = target(cfg, rate, length, real, other)
                actual = tr.describe(cfg, sd)
                d = (sd[1]-sd[0])[:-1]
                if len(d) != (hi-lo-length)*cfg['divisions']:
                    raise ValueError('Different start domain')
                models = []
                for k in [0]+cfg['budgets']:
                    prediction = forecasts.pop((c, rate, length, k))
                    scores = score(cfg, d, actual['spread'], prediction[:, :-1])
                    models.append(dict(k=k, **scores))
                rows.append(dict(length=length, actual=actual, verification=checks, models=models))
            primary = [[a for a in row['models'] if a['k'] == cfg['primary_k']][0] for row in rows]
            cases.append(dict(cutoff=c, rate=rate, lengths=rows, primary_decision=decision(primary)))
    if forecasts or cfg['primary_setting'] != [cases[0]['cutoff'], cases[0]['rate']]:
        raise ValueError('Incomplete scores or different primary setting')
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock, replay_complete_utc=sealed,
                prediction_commit='cfb099d', lock_sha256=LOCK_SHA,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                predictions_sha256=sha256(RECORD.read_bytes()).hexdigest(), settings=cfg,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                primary_decision=cases[0]['primary_decision'], cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
