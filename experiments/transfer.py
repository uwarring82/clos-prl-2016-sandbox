# SPDX-License-Identifier: MIT
"""Predict the disjoint later block using only the two frozen spectral records.

No full signal is propagated here. Protocol a13d9e7. OpenAI Codex, 2026-12-18.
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
import paired
import phase
import transfer_check as independent
from transfer_select import CONFIG, FOLDER, fs, unpack

PLAN = ROOT/'notes/2026-12-18-transfer-plan.md'
PLAN_SHA = '1ca74c19ddb6390ef5d2908d2d5260b6571b573f38375dc6d8f828190c85d324'
SELECTION = FOLDER/'selection.json'


def verify(note, expected):
    if sha256(note.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Unexpected note {note.name}')
    manifest = note.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes()).hexdigest() != digest:
            raise ValueError(f'Input changed: {name}')


def inputs():
    verify(PLAN, PLAN_SHA)
    data = json.loads(SELECTION.read_bytes())
    cfg = data['settings']
    old, baseline = fs.frozen()
    if (cfg != json.loads(CONFIG.read_bytes()) or cfg['cutoff_rate'] != old['cutoff_rate']
            or cfg['band'] != old['tie_band_sd']
            or cfg['previous_block'][1] != cfg['test_block'][0]):
        raise ValueError('Different clock, settings or threshold')
    return cfg, data, baseline


def clock(cfg):
    lo, hi = cfg['test_block']
    return lo+np.arange((hi-lo)*cfg['divisions'])/cfg['divisions']


def signal(s, x):
    """Oscillatory part only. A constant cancels in the temporal variance."""
    z = np.empty_like(x, dtype=float)
    for start in range(0, len(x), 4096):
        sl = slice(start, start+4096)
        z[sl] = 2*(np.exp(2j*np.pi*np.outer(x[sl], s.f)) @ s.c).real
    return z


def three(case, length, x):
    saved, = (r for r in case['predictions'] if r['length'] == length)
    p = sum((complex(*t['coefficient'])*np.exp(2j*np.pi*t['frequency']*x)).real
            for t in saved['terms'])
    s0, s1 = case['reference_sd']
    if not np.all(s1*s1+p >= 0):
        raise ValueError('Invalid baseline variance')
    return np.array([np.full(len(x), s0), np.sqrt(s1*s1+p)])


def predictions(cfg, selected, prior, validate):
    """Yield the baseline (k=0) and all four budgets, including the final start."""
    x = clock(cfg)
    q = cfg['divisions']
    for case in prior:
        c, r = case['cutoff'], case['rate']
        table, = (h for h in selected['spectra'] if h['cutoff'] == c)
        for k in [0]+cfg['budgets']:
            if k:
                lines = [unpack(channel, k) for channel in table['channels']]
                reduced = [signal(s, x) for s in lines]
                if validate:
                    replay = independent.prepare(c, k, lines, x)
            for length in cfg['lengths']:
                audit = None
                if k:
                    sd = np.array([phase.sliding(z, q, r, length) for z in reduced])
                    bound, = (a for a in selected['bounds'] if
                              (a['cutoff'], a['rate'], a['length'], a['k']) == (c, r, length, k))
                    if np.max(sd[1]-sd[0]) > bound['upper']+cfg['tolerance']:
                        raise ValueError('Prediction exceeds the sealed amplitude bound')
                    if validate:
                        audit = independent.check(replay, r, length, sd, cfg['band'], cfg['tolerance'])
                else:
                    sd = three(case, length, x[:len(x)-q*length+1])
                yield (c, r, length, k), sd, audit


def describe(cfg, sd):
    """All scores are half-open. Hash all labels, including the separate endpoint."""
    if sd.ndim != 2 or sd.shape[0] != 2 or sd.shape[1] < 2 or not np.all(np.isfinite(sd) & (sd >= 0)):
        raise ValueError('Expected finite nonnegative SDs and an endpoint')
    labels = paired.classes(sd[1]-sd[0], cfg['band'])+1
    d = (sd[1]-sd[0])[:-1]
    lo, q = cfg['test_block'][0], cfg['divisions']

    def point(i):
        return dict(start=lo+int(i)/q, d=float(d[i]))

    runs = []
    for i, j in phase.runs(labels[:-1] == 2):
        peak = i+np.argmax(d[i:j+1])
        runs.append(dict(first=lo+int(i)/q, last=lo+int(j)/q, samples=int(j-i+1),
                         peak=point(peak)))
    totals = np.bincount(labels[:-1], minlength=3).tolist()
    if sum(row['samples'] for row in runs) != totals[2]:
        raise ValueError('Inconsistent endpoints')
    v = sd[1, :-1]**2-sd[0, :-1]**2
    return dict(counts=totals, positive_fraction=totals[2]/len(d), runs=runs,
                minimum=point(np.argmin(d)), maximum=point(np.argmax(d)),
                spread=float(v.std()), endpoint_d=float(sd[1, -1]-sd[0, -1]),
                closest_to_band=float(np.min(abs(abs(sd[1]-sd[0])-cfg['band']))),
                labels_sha256=sha256(labels.astype(np.uint8).tobytes()).hexdigest())


def report():
    stamp, timer = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    cfg, data, baseline = inputs()
    rows = []
    for (c, rate, length, k), sd, audit in predictions(cfg, data, baseline, True):
        rows.append(dict(cutoff=c, rate=rate, length=length, k=k, prediction=describe(cfg, sd),
                         validation=audit))
    return dict(started_utc=stamp, elapsed_s=time.perf_counter()-timer, plan_commit='a13d9e7',
                plan_sha256=PLAN_SHA, script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                selection_sha256=sha256(SELECTION.read_bytes()).hexdigest(),
                baseline_sha256=data['baseline_sha256'], python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, cases=rows)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
