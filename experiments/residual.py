# SPDX-License-Identifier: MIT
"""Retrospective variance accounting at the eight starts selected from #14.

A subtraction changes a covariance contribution in the variance budget.
It does not change the Hamiltonian or regenerate the underlying signal.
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
import forecast_score as fs
import phase
import spectral as sp
from spectral_study import spectra_for
from windows_check import real_trace

PARENT = ROOT/'results/reversal/run.json'
PARENT_SHA = '545e62795c169c111a790060aae6820804a16b2cbb62e30391bc085553b9686b'
LENGTH = 60
EXTRA = [[[i, i+1], [7, 8]] for i in (1, 3, 5)]


def contrast(plus, zero):
    """The SD boundary changes when a variance term is taken out."""
    if any(not np.all(np.isfinite(v) & (v >= 0)) for v in (plus, zero)):
        raise ValueError('Nonphysical variance')
    return np.sqrt(plus)-np.sqrt(zero)


def selected(row, band):
    """Use each setting's own sampled extrema from the completed audit."""
    largest = row['models']['restore_plus']['peak']
    u = largest['start']
    if (row['length'] != LENGTH or len(row['intervals']) != 7 or largest['d'] <= band
            or any(t['first'] <= u <= t['last'] for t in row['intervals'])):
        raise ValueError('Expected seven peaks and a false alarm at the hybrid maximum')
    return np.array([t['peak_start'] for t in row['intervals']]+[u])


def products(lines, kind, rate, length):
    """Return one row per unordered pair, omitting only the difference diagonal."""
    diff = kind == 'difference'
    i, j = np.triu_indices(len(lines.f), int(diff))
    freq, centered = sp.sinusoid(lines, i, j, kind, rate, length)
    n = rate*length
    b = lines.c[j].conj() if diff else lines.c[j]
    raw = np.where(i == j, 2., 4.)*n/(n-1)*lines.c[i]*b*sp.kernel(freq, rate, length)
    return i, j, freq, raw, centered


def locate(lines, i, j, pairs):
    """Match energy indices, independent of the order of line amplitudes."""
    lookup = {tuple(p): k for k, p in enumerate(lines.indices)}
    rows = []
    for a, b in pairs:
        left, right = sorted((lookup[tuple(a)], lookup[tuple(b)]))
        k, = np.flatnonzero((i == left) & (j == right))
        rows.append(int(k))
    if len(set(rows)) != len(rows):
        raise ValueError('A pair is counted twice')
    return rows


def equal_frequencies(lines, drive, rate, quartet):
    """Two distinct products share the same signed combination of energies."""
    i, j, k, l = quartet
    index = {tuple(p): a for a, p in enumerate(lines.indices)}
    terms = []
    for pair in (((i, j), (k, l)), ((i, k), (j, l))):
        a, b = [index[t] for t in pair]
        f, c = sp.sinusoid(lines, a, b, 'difference', rate, LENGTH)
        terms.append(dict(transitions=pair, kHz=float(abs(f)*drive*1000), amplitude=float(abs(c))))
    if abs(terms[0]['kHz']-terms[1]['kHz']) >= 1e-8:
        raise ValueError('Inconsistent frequency identity')
    return terms


def detuning(lines, drive, rate, starts, ref, frozen, locked_pairs, direct, plus, band):
    """Equivalent raw and centered decompositions of the residual at one detuning."""
    n = rate*LENGTH
    scale = n/(n-1)
    avg = lines.c*sp.kernel(lines.f, rate, LENGTH)
    mean = 2*(np.exp(2j*np.pi*np.outer(starts, lines.f)) @ avg).real
    raw_offset = 2*scale*np.sum(abs(lines.c)**2)-ref
    offset = raw_offset-2*scale*np.sum(abs(avg)**2)
    rows = []
    for k in range(len(starts)):
        rows.append(dict(variance=float(direct[int(plus), k]), reference=ref,
                         frozen=float(frozen[k]), raw=dict(offset=float(raw_offset),
                         mean=float(-scale*mean[k]**2)), centered=dict(offset=float(offset)),
                         leaders=[], flips=[], extension=[], min_margin=1.))
    for kind in ('difference', 'sum'):
        i, j, freq, raw, centered = products(lines, kind, rate, LENGTH)
        keep = locate(lines, i, j, locked_pairs) if plus and kind == 'difference' else []
        extra = locate(lines, i, j, EXTRA) if keep else []
        for k, (u, row) in enumerate(zip(starts, rows, strict=True)):
            phase_factor = np.exp(2j*np.pi*freq*u)
            a, b = (raw*phase_factor).real, (centered*phase_factor).real
            if keep:
                if abs(sum(b[keep])-frozen[k]) >= 1e-10:
                    raise ValueError('Retained terms disagree with signed coefficients')
                # The retained terms already include their mean subtraction.
                row['raw']['mean'] -= float(sum(b[keep]-a[keep]))
                a[keep] = b[keep] = 0.
            row['raw'][kind], row['centered'][kind] = float(np.sum(a)), float(np.sum(b))
            v0, vp = direct[:, k]
            after = contrast(vp-b, v0) if plus else contrast(vp, v0-b)
            delta = abs(after-band)
            row['min_margin'] = min(row['min_margin'], float(delta.min()))

            def record(t):
                return dict(kind=kind, transitions=lines.indices[[i[t], j[t]]].tolist(),
                            kHz=float(abs(freq[t])*drive*1000), amplitude=float(abs(centered[t])),
                            value=float(b[t]), without=float(after[t]))

            # Rank local signed contributions by magnitude within a detuning.
            idx = np.argpartition(abs(b), -5)[-5:]
            row['leaders'].extend(record(t) for t in idx)
            row['extension'].extend(record(t) for t in extra)
            changes = np.flatnonzero((after > band) != (contrast(vp, v0) > band))
            row['flips'].extend(record(t) for t in changes)
    for row in rows:
        row['leaders'] = sorted(row['leaders'], key=lambda t: -abs(t['value']))[:5]
        for name in ('raw', 'centered'):
            error = row['reference']+row['frozen']+sum(row[name].values())-row['variance']
            row[name+'_error'] = float(error)
    return rows


def summarize(u, zero, plus, band):
    v0, vp = zero['variance'], plus['variance']
    v0star, vpstar = zero['reference'], plus['reference']
    extra = [t['value'] for t in plus['extension']]
    base = vpstar+plus['frozen']
    drops = {key: float(contrast(vp-plus['centered'][key], v0-zero['centered'][key]))
             for key in ('offset', 'difference', 'sum')}
    drops.update(plus_beats=float(contrast(vp-plus['centered']['difference'], v0)),
                 zero_beats=float(contrast(vp, v0-zero['centered']['difference'])),
                 raw_offset=float(contrast(vp-plus['raw']['offset'], v0-zero['raw']['offset'])),
                 mean=float(contrast(vp-plus['raw']['mean'], v0-zero['raw']['mean'])))
    return dict(start=float(u), d=float(contrast(vp, v0)), proxy=float(contrast(base, v0star)),
                restore_plus=float(contrast(vp, v0star)), boundary=float(band*(np.sqrt(vp)+np.sqrt(v0))),
                without_29=float(contrast(vp-extra[0], v0)),
                without_three=float(contrast(vp-sum(extra), v0)),
                six_only=float(contrast(base+sum(extra), v0star)),
                without=drops, zero=zero, plus=plus)


def evaluate(cfg, plan, case, prediction, spectra, drive):
    c, r = case['cutoff'], case['rate']
    band = cfg['band']
    old, = (w for w in case['lengths'] if w['length'] == LENGTH)
    starts = selected(old, band)
    locked, = (r0 for r0 in prediction['predictions'] if r0['length'] == LENGTH)
    terms = locked['terms']
    ref = np.square(prediction['reference_sd'])
    frozen = sum((complex(*t['coefficient'])*np.exp(2j*np.pi*t['frequency']*starts)).real
                 for t in terms)
    times = starts[:, None]+np.arange(LENGTH*r)/r
    direct = np.array([real_trace(c, f, times.ravel()).reshape(times.shape).var(axis=1, ddof=1)
                       for f in cfg['detuning_MHz']])
    rows = [detuning(s, drive, r, starts, float(ref[a]), frozen if a else np.zeros_like(starts),
                     plan['pairs'], direct, bool(a), band) for a, s in enumerate(spectra)]
    points = [summarize(u, z, p, band) for u, z, p in zip(starts, *rows, strict=True)]
    replay = []
    for pt, previous in zip(points[:-1], old['intervals'], strict=True):
        replay.extend([pt['d']-previous['peak']['full'], pt['proxy']-previous['peak']['proxy']])
    replay.append(points[-1]['restore_plus']-old['models']['restore_plus']['peak']['d'])
    errors = [abs(row[t+'_error']) for side in rows for row in side for t in ('raw', 'centered')]
    if (max(errors) >= cfg['tolerance'] or max(map(abs, replay)) >= cfg['tolerance']
            or sum(p['d'] > band for p in points) != 7 or points[-1]['d'] > band):
        raise ValueError('Failed closure against direct SDs or previous classifications')
    mass = sum(abs(complex(*t['coefficient'])) for t in terms)
    extended = mass+sum(t['amplitude'] for t in points[0]['plus']['extension'])
    shared = [equal_frequencies(s, drive, r, quartet) for s, quartet in
              zip(spectra, [(0, 1, 2, 3), (1, 2, 7, 8)], strict=True)]
    return dict(cutoff=c, rate=r, points=points, max_closure=max(errors),
                shared_kHz=dict(zero=shared[0], plus=shared[1]),
                retained_lines=[len(s.f) for s in spectra],
                max_prior_error=max(map(abs, replay)), omitted_spin=[s.omitted for s in spectra],
                six_mass=float(extended), six_upper=float(contrast(ref[1]+extended, ref[0])))


def report():
    started, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    if sha256(PARENT.read_bytes()).hexdigest() != PARENT_SHA:
        raise ValueError('Unexpected prior results')
    data = json.loads(PARENT.read_bytes())
    cfg, model, _ = phase.inputs()
    plan, locked = fs.frozen()
    if cfg != data['settings'] or plan['tie_band_sd'] != cfg['band']:
        raise ValueError('Incompatible settings')
    cases = []
    for case, prediction in zip(data['cases'], locked, strict=True):
        if any(case[k] != prediction[k] for k in ('cutoff', 'rate', 'reference_sd')):
            raise ValueError('Forecast and phase settings differ')
        signals, _ = spectra_for(cfg | {'gap_flag': 1e-12}, model, case['cutoff'])
        cases.append(evaluate(cfg, plan, case, prediction, signals, model['Om']))
    return dict(started_utc=started, elapsed_s=time.perf_counter()-clock, retrospective=True,
                base='dae466a', parent_sha256=PARENT_SHA,
                predictions_sha256=sha256(fs.RECORD.read_bytes()).hexdigest(),
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                length=LENGTH, threshold=cfg['band'], cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
