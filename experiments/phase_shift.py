# SPDX-License-Identifier: MIT
"""Exploratory origin shifts for the seven 60-period intervals.

Subdivide the crossing cells after the full-domain check. Test which
resolutions can see all intervals for arbitrary phase. OpenAI Codex,
2026-12-18.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np

SCRIPT = Path(__file__).resolve()
sys.path.insert(0, str(SCRIPT.parent))
from phase import inputs, ROOT, windows
from spectral import transitions, components


def hit_counts(intervals, stride):
    """Count runs hit by each grid offset, using inclusive integer tick pairs."""
    offsets = np.arange(stride)
    return sum(((offsets-a) % stride <= b-a).astype(int) for a, b in intervals)


def refine(cfg, row, rate, spectra):
    """Bracket each crossing with sign-definite values in units of 1/8192 period."""
    info = row['bounds']
    if (info['unresolved_cells'] or info['extra_runs'] or not row['runs']
            or info['detected_crossings'] != 2*len(row['runs'])):
        raise ValueError('Need resolved, interior excursions before refinement')
    q, factor = max(cfg['start_divisions']), 64
    ticks = q*factor
    starts = np.array([[r['first'], r['last']] for r in row['runs']])
    cells = np.rint(q*starts).astype(int)+[-1, 0]
    nodes = cells[:, :, None]*factor+np.arange(factor+1)
    times = nodes.ravel()/ticks
    sd = [np.sqrt(components(s.f, s.c, times, rate, row['length']).sum(axis=1)) for s in spectra]
    margins = (sd[1]-sd[0]).reshape(nodes.shape)-cfg['band']
    guard = info['guard']
    inner, outer, records = [], [], []
    for (left, right), (a, b) in zip(nodes, margins, strict=True):
        if not (a[0] < -guard and a[-1] > guard and b[0] > guard and b[-1] < -guard):
            raise ValueError('Check edge margins and prior classification')
        lo = int(left[a < -guard][-1])
        hi = int(right[b < -guard][0])
        i = int(left[a > guard][0])
        j = int(right[b > guard][-1])
        if not lo < i <= j < hi:
            raise ValueError('Inconsistent crossing brackets')
        records.append(dict(entry=[lo/ticks, i/ticks], exit=[j/ticks, hi/ticks],
                            width_lower=(j-i)/ticks, width_upper=(hi-lo)/ticks))
        # For an arbitrary offset in tick cell [m,m+1), one start must
        # lie inside [i,j] if i <= m < j. It can only lie strictly inside
        # (lo,hi) if lo <= m < hi. Each run counts at most once.
        inner.append((i, j-1))
        outer.append((lo, hi-1))
    grids = []
    for k in cfg['start_divisions']:
        stride = ticks//k
        lower = hit_counts(inner, stride)
        upper = hit_counts(outer, stride)
        discrete = hit_counts(np.rint(q*starts).astype(int), q//k)
        if not (np.all(lower <= upper) and np.all(lower[::factor] <= discrete)
                and np.all(discrete <= upper[::factor])):
            raise ValueError('Grid containment failed')
        grids.append(dict(divisions=k, original_grid_hits=discrete.tolist(),
                          min_hits_bounds=[int(min(lower)), int(min(upper))],
                          max_hits_bounds=[int(max(lower)), int(max(upper))],
                          fraction_all_bounds=[float(np.mean(z == len(inner))) for z in (lower, upper)]))
    fractions = [sum(b-a+1 for a, b in bounds)/ticks/(cfg['reference']-row['length'])
                 for bounds in (inner, outer)]
    if not (info['fraction_lower'] <= fractions[0] <= fractions[1] <= info['fraction_upper']):
        raise ValueError('Check continuous-duration estimates')
    return dict(ticks_per_period=ticks, intervals=records, fraction_bounds=fractions, grids=grids)


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, model, _ = inputs()
    data = (ROOT/'results/phase/run.json').read_bytes()
    record = json.loads(data)
    if record['settings'] != cfg:
        raise ValueError('Different inputs')
    cases = []
    for case in record['cases']:
        c, r = case['cutoff'], case['rate']
        p, _ = windows.clos_ed._thermal_weights(1, c, model['nbar'])
        spectra = []
        for det in cfg['detuning_MHz']:
            h = windows.clos_ed.hamiltonian(1, c, model['w'], model['eta1'], model['Om'], det)
            spectra.append(transitions(h, p, model['Om'], cfg['max_omitted_spin']))
        row, = (w for w in case['lengths'] if w['length'] == 60)
        cases.append(dict(cutoff=c, rate=r, **refine(cfg, row, r, spectra)))
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock, exploratory=True,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                run_sha256=sha256(data).hexdigest(), length=60, cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
