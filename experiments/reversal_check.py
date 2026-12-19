# SPDX-License-Identifier: MIT
"""Independent grid replay of the retrospective three-beat comparison.

One spin initially up, thermal mean 0.8, no noise. Use analytic Fock
matrix elements, a density matrix and FFT convolutions. Keep the two
sampling clocks distinct. Check the stored grid scores and the proxy
triangle bound. This does not reproduce the continuous crossing bounds.
OpenAI Codex, 2026-12-18, for human review.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.linalg import eigh
from scipy.signal import fftconvolve
from scipy.special import eval_genlaguerre, gammaln

SCRIPT = Path(__file__).resolve()
RESULTS = SCRIPT.parents[1]/'results'
LOCK = '2bba9bd0f52c04cc22473576481f66fad09e7464b97776ea78187406025a6799'
Q, BAND = 128, .001
X = 1+np.arange(3072*Q)/Q


def trace(cutoff, det):
    """Project the infinite displacement. Frequencies are in MHz."""
    r = np.arange(cutoff+1)
    m, n = np.minimum.outer(r, r), np.maximum.outer(r, r)
    d = ((.54j)**(n-m)*np.exp(.5*(gammaln(1+m)-gammaln(1+n)-.54**2))
         * eval_genlaguerre(m, n-m, .54**2))
    h = np.block([[np.diag(.724*r+.5*det), .365*d],
                  [.365*d.conj().T, np.diag(.724*r-.5*det)]])
    e, u = eigh(h, driver='evd')
    weights = (.8/1.8)**r
    rho = np.diag(np.r_[weights/weights.sum(), np.zeros_like(weights)])
    spin = np.diag(np.repeat([1., -1.], cutoff+1))
    a = (u.conj().T @ rho @ u)*(u.conj().T @ spin @ u).T
    series = []
    for times in np.array_split(X, 192):
        f = np.exp((-2j*np.pi/.730)*np.outer(times, e))
        values = np.einsum('ij,ij->i', f @ a, f.conj())
        if np.max(abs(values.imag)) > 1e-12:
            raise ValueError('Non-real spin expectation')
        series.append(values.real)
    return np.concatenate(series)


def sample_sd(z, rate, length):
    """Zero-pad the comb to the full window to end at start 3073-L."""
    n = length*rate
    comb = np.zeros(length*Q)
    comb[::Q//rate] = 1.
    sums, sq = fftconvolve(np.array([z, z*z]), comb[None, ::-1], mode='valid', axes=1)
    return np.sqrt((sq-sums*sums/n)/(n-1))


def groups(values):
    idx = np.flatnonzero(values > BAND)
    return np.split(idx, np.flatnonzero(np.diff(idx) > 1)+1) if len(idx) else []


def segment(idx):
    return dict(first=X[idx[0]], last=X[idx[-1]], samples=len(idx))


def confusion(actual, guess):
    def classes(a):
        return a < -BAND, abs(a) <= BAND, a > BAND
    table = [[int(np.sum(a & b)) for b in classes(guess)] for a in classes(actual)]
    tp = table[2][2]
    fp, fn = table[0][2]+table[1][2], sum(table[2][:2])
    return dict(matrix=table, hits=tp, misses=fn, false_alarms=fp,
                precision=tp/(tp+fp) if tp+fp else None, recall=tp/(tp+fn) if tp+fn else None)


def compare(row, case, traces):
    length, rate = row['length'], case['rate']
    z, p = [sample_sd(s, rate, length) for s in traces]
    z0, p0 = case['reference_sd']
    u = X[:len(z)]
    target, = (r for r in case['predictions'] if r['length'] == length)
    variance = np.full_like(u, p0**2)
    envelope = p0**2
    for term in target['terms']:
        cr, ci = term['coefficient']
        phi = (2*np.pi*term['frequency'])*u
        variance += cr*np.cos(phi)-ci*np.sin(phi)
        envelope += np.hypot(cr, ci)
    phat = np.sqrt(variance)
    actual = p-z
    curves = dict(proxy=phat-z0, restore_plus=p-z0, restore_zero=phat-z, full=actual)
    errors = []

    def check(a, b):
        diff = np.max(abs(np.asarray(a)-b))
        if not diff < 1e-8:
            raise ValueError('Independent grid replay mismatch')
        errors.append(float(diff))

    check([s[::Q//rate].std(ddof=1) for s in traces], case['reference_sd'])
    check(np.sqrt(envelope)-z0, row['bounds']['proxy']['triangle_upper'])
    events = groups(actual)
    for idx, ref in zip(events, row['intervals'], strict=True):
        k = idx[actual[idx].argmax()]
        hits = {key: int((d[idx] > BAND).sum()) for key, d in curves.items()}
        np.testing.assert_equal(segment(idx) | dict(peak_start=u[k], hits=hits),
                                {key: val for key, val in ref.items() if key != 'peak'})
        for key, d in curves.items():
            check(d[k], ref['peak'][key])

    # The full and matched-center counts both exclude the final complete start.
    margin = (72-length)*Q//2
    full, matched = slice(0, -1), slice(margin, len(u)-1-margin)
    np.testing.assert_equal([len(u[full]), len(u[matched])], [row['total'], row['matched_total']])
    for key, d in curves.items():
        if key == 'full':
            peak, endpoint = row['actual_peak'], row['actual_endpoint']
        else:
            model = row['models'][key]
            peak, endpoint = model['peak'], model['endpoint']
            alarms = [segment(idx) | dict(hits=int((actual[idx] > BAND).sum())) for idx in groups(d)]
            np.testing.assert_equal(alarms, model['alarms'])
            np.testing.assert_equal(sum(np.any(d[i] > BAND) for i in events), model['intervals_hit'])
            for name, sl in [('full', full), ('matched', matched)]:
                np.testing.assert_equal(confusion(actual[sl], d[sl]), model[name])
        np.testing.assert_equal(u[d.argmax()], peak['start'])
        check([d.max(), d[-1]], [peak['d'], endpoint])

    idx = np.flatnonzero(actual[:-1] > BAND)
    stats = row['corrections']
    if len(idx):
        for name, delta in [('plus', p[idx]-phat[idx]), ('zero', z0-z[idx])]:
            check([delta.min(), delta.mean(), delta.max()], [stats[name][k] for k in ('min', 'mean', 'max')])
            np.testing.assert_equal(np.sum(delta > 0), stats[name]['above_zero'])
        a, b = [curves[key][idx] > BAND for key in ('restore_plus', 'restore_zero')]
        counts = [[int(np.sum((a == i) & (b == j))) for j in (0, 1)] for i in (0, 1)]
        np.testing.assert_equal(counts, stats['single_repair_hits'])
    elif stats is not None:
        raise ValueError('No actual positives for correction statistics')
    if 'detail' in row:
        detail = row['detail']
        select = (u >= 119.5) & (u <= 123.25)
        np.testing.assert_equal([detail['first'], detail['step']], [119.5, 1/Q])
        for key, d in curves.items():
            check(d[select], detail['curves'][key])
    return dict(cutoff=case['cutoff'], rate=rate, length=length, positives=len(idx),
                true_intervals=len(events), max_abs_error=max(errors))


def report():
    started = datetime.now(timezone.utc).isoformat()
    raw = (RESULTS/'reversal/run.json').read_bytes()
    predictions = (RESULTS/'forecast/predictions.json').read_bytes()
    run = json.loads(raw)
    if sha256(predictions).hexdigest() != LOCK or run['predictions_sha256'] != LOCK:
        raise ValueError('Expected the frozen coefficients')
    rows, signals = [], {}
    for case, saved in zip(json.loads(predictions)['cases'], run['cases'], strict=True):
        for name in ('cutoff', 'rate', 'reference_sd'):
            np.testing.assert_equal(case[name], saved[name])
        c = case['cutoff']
        if c not in signals:
            signals[c] = [trace(c, f) for f in (0., .70)]
        np.testing.assert_equal([r['length'] for r in saved['lengths']], [60, 72])
        rows.extend(compare(r, case, signals[c]) for r in saved['lengths'])
    return dict(started_utc=started, script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                run_sha256=sha256(raw).hexdigest(), predictions_sha256=LOCK,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                confusion_matrices_checked=6*len(rows), cases=rows)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
