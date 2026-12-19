# SPDX-License-Identifier: MIT
"""Matched one-ion window positions, protocol 60e6f6f. OpenAI Codex, 2026-12-18."""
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
import paired
import spectral as sp

PLAN = ROOT/'notes/2026-12-18-spectral-plan.md'
PLAN_SHA = '44e0636c693bdb6ad286b7af71da98d88acf248b7f03c5e8e391b14c51ac99c0'


def inputs():
    if sha256(PLAN.read_bytes()).hexdigest() != PLAN_SHA:
        raise ValueError('Different spectral protocol')
    manifest = PLAN.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
            raise ValueError(f'Protocol input differs: {name}')
    cfg = json.loads((ROOT/'experiments/protocols/spectral.json').read_bytes())
    prior = json.loads((ROOT/'results/paired/run.json').read_bytes())
    follow = json.loads((ROOT/'results/paired/followup.json').read_bytes())
    paired_cfg, parent, model, _ = paired.inputs()
    if (paired_cfg != prior['settings'] or cfg['tie_band_sd'] != paired_cfg['tie_band']
            or cfg['detuning_MHz'] != paired_cfg['detuning_MHz']
            or cfg['first_start'] != parent['start_periods']
            or cfg['reference'] != paired_cfg['reference']
            or cfg['last_common_start'] != cfg['reference']+cfg['first_start']-max(cfg['lengths'])):
        raise ValueError('Incompatible settings')
    exceptions = [row[0] for row in follow['cases'][0]['above_band']]
    return cfg, model, prior, exceptions


def spectra_for(cfg, model, cutoff):
    engine = paired.windows.clos_ed
    p, _ = engine._thermal_weights(1, cutoff, model['nbar'])
    signals, diagnostics = [], []
    for det in cfg['detuning_MHz']:
        h = engine.hamiltonian(1, cutoff, model['w'], model['eta1'], model['Om'], det)
        s = sp.transitions(h, p, model['Om'], cfg['max_omitted_spin'])
        ordered = np.argsort(s.f)
        near = np.flatnonzero(np.diff(s.f[ordered]) <= cfg['gap_flag'])
        diagnostics.append(dict(detuning_MHz=det, total=s.total, retained=len(s.f),
                                omitted_spin_bound=s.omitted,
                                closest_spacing=float(np.min(np.diff(s.f[ordered]))),
                                close_neighbors=[s.indices[ordered[i:i+2]].tolist() for i in near]))
        signals.append(s)
    return signals, diagnostics


def validate(cfg, cutoff, rate, signals, prior, exceptions):
    """Compare every recovered sample SD to direct slices of the real-basis replay."""
    band = cfg['tie_band_sd']
    times = cfg['first_start']+np.arange(cfg['reference']*rate)/rate
    z = [paired.real_trace(cutoff, f, times) for f in cfg['detuning_MHz']]
    windows, checks = {}, []
    for length in cfg['lengths']+[cfg['reference']]:
        starts = cfg['first_start']+np.arange(cfg['reference']-length+1)
        groups = np.array([sp.components(s.f, s.c, starts, rate, length) for s in signals])
        sd = np.sqrt(groups.sum(axis=2))
        d = sd[1]-sd[0]
        direct = np.array([[trace[i*rate:(i+length)*rate].std(ddof=1)
                            for i in range(len(starts))] for trace in z])
        ref = direct[1]-direct[0]
        errors = np.max(np.abs(np.vstack([sd-direct, d-ref])), axis=1)
        if not np.all(errors < cfg['replay_tolerance']):
            raise ValueError(f'Spectral error at {cutoff}, {rate}, {length}: {errors}')
        np.testing.assert_array_equal(paired.classes(d, band), paired.classes(ref, band))
        counts = paired.counts(d, band)
        if length == cfg['reference']:
            if d[0] >= -band:
                raise ValueError('Reference ordering changed')
        elif [cutoff, rate] == cfg['cutoff_rate'][0]:
            old, = (w for w in prior['durations'] if w['length'] == length)
            if (counts != old['integer_starts']
                    or paired.counts(d[::length], band) != old['disjoint']):
                raise ValueError('Prior counts disagree')
            if length == max(cfg['lengths']) and starts[d > band].tolist() != exceptions:
                raise ValueError('Exception positions differ')
        checks.append(dict(length=length, counts=counts, first_sd=sd[:, 0].tolist(),
                           max_error_zero_positive_difference=errors.tolist()))
        windows[length] = (starts, groups, sd.sum(axis=0))
    return windows, checks


def share(term, total):
    """Signed contribution to variance across positions, including covariance."""
    x = total-total.mean()
    return float((term-term.mean()) @ x/(x @ x))


def summarize(starts, groups, sd_sum, band):
    v = (groups[1]-groups[0]).sum(axis=1)
    b, s = (groups[1]-groups[0])[:, 1:].T
    return dict(first=int(starts[0]), last=int(starts[-1]),
                counts=paired.counts(v/sd_sum, band), mean_V=float(v.mean()),
                spread_V=float(v.std()), spread_B=float(b.std()), spread_S=float(s.std()),
                spread_B_by_detuning=groups[:, :, 1].std(axis=1).tolist(),
                share_B=share(b, v), share_S=share(s, v))


def analyze(cfg, spectra, rate, windows, exceptions):
    lengths = cfg['lengths']
    short, long = lengths
    count, band = cfg['leading_terms'], cfg['tie_band_sd']
    rankings = [sp.leaders(spectra, rate, l, count) for l in lengths]
    # Stable row indices identify the same line pair at both durations.
    keys = list(dict.fromkeys(rankings[0]+rankings[1]))
    rows, comparisons = [], []
    for det, kind, i, j in keys:
        spec = spectra[det]
        rows.append(dict(detuning_MHz=cfg['detuning_MHz'][det], kind=kind,
                         transitions=spec.indices[[i, j]].tolist(),
                         gaps=spec.f[[i, j]].tolist(), windows=[]))
    for length, ranking in zip(lengths, rankings, strict=True):
        starts, groups, sd_sum = windows[length]
        common = len(windows[long][0])
        offset = (long-length)//2
        sl = slice(offset, offset+common)
        fixed = summarize(starts[:common], groups[:, :common], sd_sum[:common], band)
        aligned = summarize(starts[sl], groups[:, sl], sd_sum[sl], band)
        contrast = groups[1]-groups[0]
        v = contrast[sl].sum(axis=1)
        terms = []
        for row, (det, kind, i, j) in zip(rows, keys, strict=True):
            freq, coef = sp.sinusoid(spectra[det], i, j, kind, rate, length)
            coef *= 1 if det else -1
            signal = (coef*np.exp(2j*np.pi*freq*starts)).real
            row['frequency'] = float(freq)
            row['windows'].append(dict(length=length, amplitude=float(abs(coef)),
                                       signed_coefficient=[float(coef.real), float(coef.imag)],
                                       share=share(signal[sl], v)))
            terms.append(signal)
        terms = np.array(terms)
        residuals = []
        for k in (1, count):
            residual = v-terms[:k, sl].sum(axis=0)
            residuals.append(dict(removed_short_leaders=k, spread=float(residual.std()),
                                  fixed_threshold=paired.counts(residual/sd_sum[sl], band)))
        examples = []
        for x in [cfg['first_start']]+exceptions:
            idx = x-cfg['first_start']
            examples.append(dict(start=x, D_B_S=contrast[idx].tolist(),
                                 difference=float(contrast[idx].sum()/sd_sum[idx]),
                                 terms=terms[:, idx].tolist()))
        comparisons.append(dict(length=length, ranking=[keys.index(k) for k in ranking],
                                aligned=aligned, same_start=fixed,
                                residuals=residuals, examples=examples))
    return rows, comparisons


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, model, prior, exceptions = inputs()
    cases = []
    for cutoff, rate in cfg['cutoff_rate']:
        signals, info = spectra_for(cfg, model, cutoff)
        windows, checks = validate(cfg, cutoff, rate, signals, prior, exceptions)
        rows, results = analyze(cfg, signals, rate, windows, exceptions)
        cases.append(dict(cutoff=cutoff, rate=rate, spectra=info, checks=checks,
                          terms=rows, comparisons=results))
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                protocol_commit='60e6f6f', protocol_sha256=PLAN_SHA,
                scripts={p.name: sha256(p.read_bytes()).hexdigest()
                         for p in (SCRIPT, Path(sp.__file__))},
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                settings=cfg, cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
