# SPDX-License-Identifier: MIT
"""Paired one-ion windows, frozen at 59fb6fe. OpenAI Codex, 2026-12-18.

Run python -I experiments/paired.py at the repository root.
Rebuild both traces without resetting the state at block boundaries.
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
import windows
from windows_check import real_trace

PLAN = ROOT/'notes/2026-12-18-paired-plan.md'
PLAN_SHA = '366f468545412539a539368fb7f28b368110ef7e2d77fe6354e1eb2cecad8969'


def inputs():
    if sha256(PLAN.read_bytes()).hexdigest() != PLAN_SHA:
        raise ValueError('Different paired protocol')
    manifest = PLAN.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
            raise ValueError(f'Protocol input differs: {name}')
    cfg = json.loads((ROOT/'experiments/protocols/paired.json').read_text())
    parent, model = windows.inputs()
    record = json.loads((ROOT/'results/windows/run.json').read_text())
    if (parent != record['settings'] or cfg['lengths']+[cfg['reference']] != parent['length_periods']
            or cfg['primary_length'] != cfg['lengths'][0] or cfg['integer_start_stride'] != 1):
        raise ValueError('Incompatible grids')
    return cfg, parent, model, record


def classes(d, band):
    """Both endpoints of the near-tie interval count as ties."""
    d = np.asarray(d)
    if not np.all(np.isfinite(d)) or not np.isfinite(band) or band < 0:
        raise ValueError('Invalid difference or band')
    return np.where(d > band, 1, np.where(d < -band, -1, 0))


def counts(d, band):
    if np.ndim(d) != 1 or len(d) == 0:
        raise ValueError('Need a nonempty vector of differences')
    neg, ties, pos = np.bincount(classes(d, band)+1, minlength=3).tolist()
    return dict(pairs=len(d), positive=pos, near_tie=ties, negative=neg,
                positive_fraction=pos/len(d))


def rolling_sd(z, rate, length):
    """Sample SD at every integer start from first and second moments."""
    if rate < 1 or len(z) % rate or not 1 <= length <= len(z)//rate:
        raise ValueError('Need complete periods and a valid length')
    n = rate*length
    periods = np.asarray(z, dtype=float).reshape(-1, rate)

    def totals(a):
        sums = np.r_[0., np.cumsum(a.sum(axis=1))]
        return sums[length:]-sums[:-length]

    ss = totals(periods**2)-totals(periods)**2/n
    if not np.all(np.isfinite(ss)) or min(ss) < -1e-8:
        raise ValueError('Invalid centered sum of squares')
    return np.sqrt(np.maximum(0, ss)/(n-1))


def pair_sd(traces, rate, length):
    """Columns are zero and positive detuning SDs, followed by their difference."""
    zero, positive = (rolling_sd(z, rate, length) for z in traces)
    return np.column_stack((zero, positive, positive-zero))


def replay(cfg, parent, model, record):
    """Propagate each cutoff once per detuning. Check the original 120 SDs."""
    x = windows.grid(parent)
    rmax = max(parent['samples_per_period'])
    primary = parent['primary_cutoff'], parent['primary_samples_per_period']
    reference = {(group['detuning_MHz'], case['cutoff'], series['rate']):
                 [w['sd'] for w in series['windows']]
                 for group in record['results'] for case in group['cases']
                 for series in case['series']}
    prefixes, cases, full = [], {}, {}
    tolerance = cfg['verification_tolerance']
    for c in parent['cutoffs']:
        p, _ = windows.clos_ed._thermal_weights(1, c, model['nbar'])
        traces = []
        for f in cfg['detuning_MHz']:
            h = windows.clos_ed.hamiltonian(1, c, model['w'], model['eta1'], model['Om'], f)
            z = windows.propagate(h, p, x/model['Om'])
            if not np.all(np.abs(z) <= 1+tolerance):
                raise ValueError('Spin bound failed')
            traces.append(z)
        for rate in parent['samples_per_period']:
            if rmax % rate:
                raise ValueError('Cadences must nest')
            sampled = [z[::rmax//rate] for z in traces]
            pairs = {l: pair_sd(sampled, rate, l) for l in parent['length_periods']}
            for i, f in enumerate(cfg['detuning_MHz']):
                prefix = np.array([pairs[l][0, i] for l in parent['length_periods']])
                prefixes.extend(abs(prefix-reference[f, c, rate]))
            long = pairs[cfg['reference']][0]
            length = cfg['primary_length']
            cases[c, rate] = (pairs[length][::length, 2].copy(), long.copy())
            if (c, rate) == primary:
                full = pairs
    if len(prefixes) != 120 or not np.all(np.array(prefixes) < tolerance):
        raise ValueError('Earlier SDs did not reproduce')
    return cases, full, float(max(prefixes))


def independent(cfg, parent, full):
    """Use a real Fock basis, fresh time grid and direct SDs on each slice."""
    rate = parent['primary_samples_per_period']
    limit = cfg['verification_tolerance']
    x = parent['start_periods']+np.arange(cfg['reference']*rate)/rate
    traces = [real_trace(parent['primary_cutoff'], f, x) for f in cfg['detuning_MHz']]
    if not np.all(np.abs(traces) <= 1+limit):
        raise ValueError('Real-basis spin bound failed')
    out = []
    for length in cfg['lengths']+[cfg['reference']]:
        sliced = np.array([[s[start*rate:(start+length)*rate].std(ddof=1) for s in traces]
                           for start in range(cfg['reference']-length+1)])
        d = sliced[:, 1]-sliced[:, 0]
        expected = full[length]
        error = float(np.max(abs(expected-np.column_stack((sliced, d)))))
        if not error < limit:
            raise ValueError('Disagreement with real-basis replay')
        np.testing.assert_array_equal(classes(d, cfg['tie_band']),
                                      classes(expected[:, 2], cfg['tie_band']))
        out.append(dict(length=length, pairs=len(d), max_error=error))
    return out


def numerics(cases, cfg, parent):
    c, r = parent['primary_cutoff'], parent['primary_samples_per_period']
    fine_c, fine_r = max(parent['cutoffs']), max(parent['samples_per_period'])
    band = cfg['tie_band']
    ref = cases[c, r][0]
    labels = classes(ref, band)
    rows, fine = [], []
    tests = {(fine_c, r): 'cutoff', (c, fine_r): 'cadence'}
    for (cutoff, rate), (d, long) in cases.items():
        new = classes(d, band)
        change = float(max(abs(d-ref)))
        item = dict(cutoff=cutoff, rate=rate, long_sd=long[:2].tolist(),
                    long_difference=float(long[2]), long_negative=bool(long[2] < -band),
                    counts=counts(d, band), max_change=change,
                    changed=int(sum(new != labels)), opposite=int(sum(new*labels == -1)),
                    differences=d.tolist())
        if (cutoff, rate) in tests:
            test = tests[cutoff, rate]
            limit = cfg['sensitivity_limits'][test]
            item['sensitivity'] = dict(test=test, limit=limit, flagged=change > limit)
        if cutoff in (c, fine_c) and rate in (r, fine_r):
            fine.append(new > 0)
        rows.append(item)
    if len(fine) != 4:
        raise ValueError('Missing refined control')
    return dict(cases=rows, positive_in_all_four=int(np.all(fine, axis=0).sum()),
                positive_in_any_four=int(np.any(fine, axis=0).sum()))


def analyze(cfg, parent, full):
    band, length = cfg['tie_band'], cfg['primary_length']
    values = full[length][::length]
    start = parent['start_periods']+length*np.arange(len(values))
    d = values[:, 2]
    first = dict(counts=counts(d, band), excluding_first=counts(d[1:], band),
                 other_bands=[dict(band=b, **counts(d, b)) for b in cfg['other_bands']],
                 min_p10_p50_p90_max=np.quantile(d, [0, .1, .5, .9, 1], method='linear').tolist(),
                 columns=['start_periods', 'sd_zero', 'sd_positive', 'difference'],
                 rows=np.column_stack((start, values)).tolist())
    shifts = [dict(offset=k, **counts(full[length][k::length, 2], band)) for k in range(length)]
    lengths = [dict(length=l, disjoint=counts(full[l][::l, 2], band),
                    integer_starts=counts(full[l][:, 2], band)) for l in cfg['lengths']]
    return dict(primary=first, offsets=shifts, durations=lengths)


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, parent, model, record = inputs()
    cases, full, error = replay(cfg, parent, model, record)
    check = independent(cfg, parent, full)
    result = analyze(cfg, parent, full)
    result['numerics'] = numerics(cases, cfg, parent)
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                protocol_commit='59fb6fe', protocol_sha256=PLAN_SHA,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                settings=cfg, earlier_sd_max_error=error, independent=check, **result)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
