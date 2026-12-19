# SPDX-License-Identifier: MIT
"""Three fixed beats at unseen window lengths, protocol 0687759.

No propagation or new target windows. OpenAI Codex, 2026-12-18.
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
from spectral import centered

PLAN = ROOT/'notes/2026-12-18-forecast-plan.md'
PLAN_SHA = 'f38a645b209d58e6d8f2816c055403244d7cb9ab9002ff3f0ec22a2ea1352e88'


def inputs():
    if sha256(PLAN.read_bytes()).hexdigest() != PLAN_SHA:
        raise ValueError('Different prediction plan')
    manifest = PLAN.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
            raise ValueError(f'Protocol input differs: {name}')
    cfg = json.loads((ROOT/'experiments/protocols/prediction.json').read_bytes())
    prior = json.loads((ROOT/'results/spectral/run.json').read_bytes())
    if (cfg['anchor_start'] != [1, cfg['reference']-max(cfg['lengths'])+1]
            or cfg['detuning_MHz'] != prior['settings']['detuning_MHz']
            or cfg['tie_band_sd'] != prior['settings']['tie_band_sd']):
        raise ValueError('Incompatible grids or observables')
    return cfg, prior['cases']


def starts(cfg, length):
    """Integer starts with the same sample center for every length at one rate."""
    first, last = cfg['anchor_start']
    delta = max(cfg['lengths'])-length
    if length not in cfg['lengths'] or delta % 2:
        raise ValueError('Unknown or nonconforming length')
    return np.arange(first, last+1)+delta//2


def response(a, b, rate, length):
    n = rate*length
    return (4*n/(n-1))*centered(a, -b, rate, length)


def transfer(cfg, case, length):
    """Remove only the known 12-period response, then apply the new one."""
    out = []
    rate = case['rate']
    for pair in cfg['pairs']:
        term, = (t for t in case['terms'] if t['detuning_MHz'] == cfg['detuning_MHz'][1]
                 and t['kind'] == 'difference' and t['transitions'] == pair)
        a, b = term['gaps']
        base, check = cfg['transfer_from'], cfg['check_at']
        w = {k['length']: complex(*k['signed_coefficient']) for k in term['windows']}
        factor = response(a, b, rate, base)
        if abs(factor) < cfg['coefficient_tolerance']:
            raise ValueError('Cannot invert the reference response')
        scale = w[base]/factor
        error = abs(scale*response(a, b, rate, check)-w[check])
        if not error < cfg['coefficient_tolerance']:
            raise ValueError('Failed 48-period check')
        c = scale*response(a, b, rate, length)
        out.append(dict(frequency=a-b, coefficient=[float(c.real), float(c.imag)],
                        check_error=float(error)))
    return out


def series(cfg, reference_sd, length, terms):
    """Reconstruct point predictions from the sealed coefficients and grid."""
    u = starts(cfg, length)
    p = sum((complex(*t['coefficient'])*np.exp(2j*np.pi*t['frequency']*u)).real
            for t in terms)
    zero, plus = reference_sd
    var = plus**2+p
    if not np.all(np.isfinite(var) & (var >= 0)):
        raise ValueError('Unphysical predicted variance')
    return p, np.sqrt(var)-zero


def predict(cfg, case):
    old, = (item for item in case['comparisons'] if item['length'] == cfg['check_at'])
    ref, = (w for w in case['checks'] if w['length'] == cfg['reference'])
    sd = ref['first_sd']
    band = cfg['tie_band_sd']
    if sd[1]-sd[0] >= -band or old['aligned']['counts']['pairs'] != 3025:
        raise ValueError('Unexpected reference or baseline')
    rows = []
    for length in cfg['lengths']:
        u = starts(cfg, length)
        terms = transfer(cfg, case, length)
        p, d = series(cfg, sd, length, terms)
        labels = (d > band).astype(int)-(d < -band).astype(int)
        rows.append(dict(length=length, start_first_last=[int(u[0]), int(u[-1])],
                         terms=terms, spread=float(p.std()),
                         inverse_length=old['aligned']['spread_V']*cfg['check_at']/length,
                         counts_negative_tie_positive=np.bincount(labels+1, minlength=3).tolist()))
    return dict(cutoff=case['cutoff'], rate=case['rate'], reference_sd=sd, predictions=rows)


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, prior = inputs()
    if cfg['cutoff_rate'] != [[c['cutoff'], c['rate']] for c in prior]:
        raise ValueError('Different numerical settings')
    cases = [predict(cfg, c) for c in prior]
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                protocol_commit='0687759', protocol_sha256=PLAN_SHA,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                settings=cfg, cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
