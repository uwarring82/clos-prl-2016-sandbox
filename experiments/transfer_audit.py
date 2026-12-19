# SPDX-License-Identifier: MIT
"""Replay the later block independently of the transfer scorer.

Use a thermal density matrix with analytic Laguerre matrix elements for
the full signal, real trigonometric sums for frozen predictions and an
FFT sampling comb for both. OpenAI Codex, 2026-12-18, for human review.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import time
from unittest.mock import patch

import numpy as np

SCRIPT = Path(__file__).resolve()
sys.path.insert(0, str(SCRIPT.parent))
import reversal_check as grid

FOLDER = SCRIPT.parents[1]/'results/transfer'
LOCK = '0d5772b2668893300a70f2d390a1a2aa58f70d676dfc7c8047e10046c11d7bdf'
X = 3073+np.arange(3072*grid.Q)/grid.Q


def reduced(channel, k):
    lines = np.asarray(channel['lines'][:k])
    real, imag = 2*lines[:, 3:5].T
    chunks = []
    for t in np.array_split(X, 128):
        phi = 2*np.pi*np.outer(t, lines[:, 2])
        chunks.append(np.cos(phi) @ real - np.sin(phi) @ imag)
    return np.concatenate(chunks)


def baseline(case, length):
    z, p = case['reference_sd']
    t = X[:len(X)-length*grid.Q+1]
    row, = (r for r in case['predictions'] if r['length'] == length)
    variance = np.full_like(t, p*p)
    for term in row['terms']:
        real, imag = term['coefficient']
        phi = 2*np.pi*term['frequency']*t
        variance += real*np.cos(phi)-imag*np.sin(phi)
    return np.full_like(t, z), np.sqrt(variance)


def check(errors, observed, saved):
    diff = float(np.max(abs(np.asarray(observed)-saved)))
    if not diff < 1e-8:
        raise ValueError(f'Independent replay discrepancy {diff}')
    errors.append(diff)


def verify_grid(sd, saved, errors, signals=None, rate=None, length=None):
    """Digest every start, but count and score only the half-open interval."""
    z, p = sd
    all_d = p-z
    d = all_d[:-1]
    labels = np.where(all_d < -grid.BAND, 0, np.where(all_d > grid.BAND, 2, 1)).astype('u1')
    np.testing.assert_equal(sha256(labels.tobytes()).hexdigest(), saved['labels_sha256'])
    np.testing.assert_equal(np.bincount(labels[:-1], minlength=3).tolist(), saved['counts'])
    np.testing.assert_equal(float((d > grid.BAND).mean()), saved['positive_fraction'])
    spread = (p*p-z*z)[:-1].std()
    check(errors, [spread, all_d[-1], abs(abs(all_d)-grid.BAND).min()],
          [saved['spread'], saved['endpoint_d'], saved['closest_to_band']])

    def point(i, ref):
        np.testing.assert_equal(X[i], ref['start'])
        check(errors, d[i], ref['d'])

    point(d.argmin(), saved['minimum'])
    point(d.argmax(), saved['maximum'])
    runs = grid.groups(d)
    for idx, ref in zip(runs, saved['runs'], strict=True):
        np.testing.assert_equal([X[idx[0]], X[idx[-1]], len(idx)],
                                [ref['first'], ref['last'], ref['samples']])
        point(idx[d[idx].argmax()], ref['peak'])

    if signals is not None:
        # Check both sides of each target class boundary by direct sampling.
        edges = np.flatnonzero(np.diff(labels))
        indices = np.unique(np.r_[0, len(d), d.argmin(), d.argmax(), edges, edges+1])
        for series, values in zip(signals, sd, strict=True):
            direct = [series[i:i+length*grid.Q:grid.Q//rate].std(ddof=1) for i in indices]
            check(errors, direct, values[indices])
    return d, runs, spread


def verify_model(actual, predicted, k, saved, errors):
    d, runs, spread = actual
    guess, alarms, pred_spread = predicted
    metrics = grid.confusion(d, guess)
    hits = [int(np.sum(guess[i] > grid.BAND)) for i in runs]
    overlaps = [int(np.sum(d[i] > grid.BAND)) for i in alarms]
    n = sum(h > 0 for h in hits)
    fraction = n/len(runs) if runs else None
    meets = ((metrics['precision'] or 0.) >= .9 and metrics['recall'] >= .9 and fraction >= .8
             if runs else not alarms)
    metrics.update(k=k, hits_per_actual_run=hits, hits_per_predicted_run=overlaps,
                   runs_hit=n, interval_recall=fraction, wholly_false_runs=overlaps.count(0),
                   predicted_fraction=float((guess > grid.BAND).mean()), meets_condition=meets)
    delta = guess-d
    errors_out = dict(mean_signed_error=delta.mean(), rmse=np.sqrt(np.mean(delta**2)),
                      max_absolute_error=abs(delta).max(), spread_relative_error=pred_spread/spread-1)
    np.testing.assert_equal(metrics, {key: v for key, v in saved.items() if key not in errors_out})
    check(errors, list(errors_out.values()), [saved[key] for key in errors_out])
    return meets


def report():
    started, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    raw = (FOLDER/'scores.json').read_bytes()
    predictions = (FOLDER/'predictions.json').read_bytes()
    selection = (FOLDER/'selection.json').read_bytes()
    old = (FOLDER.parent/'forecast/predictions.json').read_bytes()
    scores, frozen, selected = map(json.loads, (raw, predictions, selection))
    np.testing.assert_equal([sha256(predictions).hexdigest(), scores['predictions_sha256']], [LOCK]*2)
    np.testing.assert_equal(sha256(selection).hexdigest(), frozen['selection_sha256'])
    np.testing.assert_equal(sha256(old).hexdigest(), frozen['baseline_sha256'])
    np.testing.assert_equal(scores['settings'], selected['settings'])
    np.testing.assert_equal(scores['primary_decision'], scores['cases'][0]['primary_decision'])
    records = {(r['cutoff'], r['rate'], r['length'], r['k']): r['prediction']
               for r in frozen['cases']}
    np.testing.assert_equal(len(records), len(frozen['cases']))
    errors, targets, models = [], 0, 0
    full, traces = {}, {}
    for pair, case in zip(selected['settings']['cutoff_rate'], scores['cases'], strict=True):
        c, rate = pair
        np.testing.assert_equal([case['cutoff'], case['rate']], pair)
        prior, = (r for r in json.loads(old)['cases'] if [r['cutoff'], r['rate']] == pair)
        if c not in full:
            with patch.object(grid, 'X', X):
                full[c] = [grid.trace(c, det) for det in (0., .70)]
            spectrum, = (r for r in selected['spectra'] if r['cutoff'] == c)
            for k in (8, 16, 32, 64):
                traces[c, k] = [reduced(ch, k) for ch in spectrum['channels']]
        primary, positives = [], False
        for length, row in zip((60, 72), case['lengths'], strict=True):
            np.testing.assert_equal(row['length'], length)
            sd = [grid.sample_sd(z, rate, length) for z in full[c]]
            actual = verify_grid(sd, row['actual'], errors, full[c], rate, length)
            positives |= bool(actual[1])
            targets += 1
            for k, saved in zip((0, 8, 16, 32, 64), row['models'], strict=True):
                record = records.pop((c, rate, length, k))
                sd = ([grid.sample_sd(z, rate, length) for z in traces[c, k]]
                      if k else baseline(prior, length))
                predicted = verify_grid(sd, record, errors)
                meets = verify_model(actual, predicted, k, saved, errors)
                if k == 32:
                    primary.append(meets)
                models += 1
        decision = 'fail' if not all(primary) else ('pass' if positives else 'sensitivity untested')
        np.testing.assert_equal(case['primary_decision'], decision)
    np.testing.assert_equal(list(records), [])
    return dict(started_utc=started, elapsed_s=time.perf_counter()-clock,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                scores_sha256=sha256(raw).hexdigest(), predictions_sha256=LOCK,
                target_grids_checked=targets, prediction_grids_checked=models,
                confusion_matrices_checked=models, max_abs_error=max(errors))


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
