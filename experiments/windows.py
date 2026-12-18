# SPDX-License-Identifier: MIT
"""One-ion time-window control. OpenAI Codex, 2026-12-18, for human review.

Run python -I experiments/windows.py from the repository root.
Only the frozen protocol and the pinned model enter the computation.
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
from scipy.linalg import eigh, expm

SCRIPT = Path(__file__).resolve()
ROOT = SCRIPT.parents[1]
sys.path.insert(0, str(ROOT/'numerics'))
import clos_ed

PLAN = ROOT/'notes/2026-12-18-windows-plan.md'
SETTINGS = ROOT/'experiments/protocols/windows.json'
PLAN_SHA = 'a3bad8dd8e8ca7bb13e88fe836b2e9d21ea10fd891409aed45b633e0b7745b20'


def inputs():
    """Reject model or protocol drift. The separate verifier checks the DFN stamp."""
    if sha256(PLAN.read_bytes()).hexdigest() != PLAN_SHA:
        raise ValueError('Protocol mismatch')
    manifest = PLAN.read_text().split('```sha256\n')[1].split('```')[0]
    pins = {name: h for h, name in (line.split('  ') for line in manifest.splitlines())}

    def checked(path):
        data = path.read_bytes().replace(b'\r\n', b'\n')
        if sha256(data).hexdigest() != pins[path.relative_to(ROOT).as_posix()]:
            raise ValueError(f'Input mismatch for {path.name}')
        return data

    cfg = json.loads(checked(SETTINGS))
    model = json.loads(checked(ROOT/cfg['model']))
    checked(Path(clos_ed.__file__).resolve())
    return cfg, model


def grid(cfg):
    rate = max(cfg['samples_per_period'])
    return cfg['start_periods'] + np.arange(rate*max(cfg['length_periods']))/rate


def propagate(h, p, times_us):
    """Tr(rho(t) sigma_z) in blocks, using the energy basis of a fixed H."""
    e, v = eigh(h)
    up = v[:len(p)]
    rho = up.conj().T @ (p[:, None]*up)
    z = 2*up.conj().T @ up - np.eye(len(e))
    coeff = rho*z.T
    angular = -2j*np.pi*(e-e[0])
    result = np.empty(len(times_us))
    for start in range(0, len(times_us), 4096):
        sl = slice(start, start+4096)
        phase = np.exp(times_us[sl, None]*angular)
        result[sl] = np.einsum('ij,ij->i', phase @ coeff, phase.conj()).real
    return result


def direct_check(h, p, drive, x, trace, cfg):
    """Check actual stored samples plus x=0 using U and down-spin probabilities."""
    rate = max(cfg['samples_per_period'])
    cadence = cfg['primary_samples_per_period']
    select = np.array([0, 12*rate, 192*rate, len(x)-rate//cadence])
    points = np.r_[0., x[select]]
    values = np.r_[propagate(h, p, np.array([0.])), trace[select]]
    direct = []
    for period in points:
        u = expm((-2j*np.pi*period/drive)*h)
        down = u[len(p):, :len(p)]
        direct.append(1-2*(np.abs(down)**2).sum(axis=0) @ p)
    error = float(max(abs(values-direct)))
    tol = cfg['max_absolute_change']['direct_propagation']
    if not (error < tol and abs(values[0]-1) < tol):
        raise ValueError('Direct propagation check failed')
    return dict(periods=points.tolist(), spectral=values.tolist(),
                direct=direct, max_error=error)


def windows(trace, rate, cfg):
    """Evaluate every requested length on the same prefix grid."""
    finest = max(cfg['samples_per_period'])
    if finest % rate or len(trace) != finest*max(cfg['length_periods']):
        raise ValueError('Non-nested cadence or incomplete trace')
    sampled = trace[::finest//rate]
    rows = []
    for length in cfg['length_periods']:
        z = sampled[:length*rate]
        rows.append(dict(periods=length, count=len(z), mean=float(z.mean()),
                         sd=float(z.std(ddof=cfg['sd_ddof'])), sd0=float(z.std())))
    short, long = rows[0]['sd'], rows[-1]['sd']
    return dict(rate=rate, windows=rows, contrast=short-long,
                ratio=short/long if long else None)


def blocks(z, size):
    """Partition total sample variance into within- and between-block terms."""
    rows = z.reshape(-1, size)
    means = rows.mean(axis=1)
    sd = rows.std(axis=1, ddof=1)
    within = (size-1)*np.sum(sd**2)/(len(z)-1)
    between = size*np.sum((means-z.mean())**2)/(len(z)-1)
    np.testing.assert_allclose(within+between, z.var(ddof=1), rtol=0, atol=1e-13)
    quantiles = np.quantile(sd, [0, .1, .5, .9, 1], method='linear')
    return dict(count=len(rows), size=size, first=float(sd[0]),
                strictly_below_first=int(np.sum(sd < sd[0])),
                min_p10_p50_p90_max=quantiles.tolist(),
                variance_within=float(within), variance_between=float(between))


def delta(a, b):
    """Absolute changes in the five SDs and the signed short-long contrast."""
    changes = [abs(u['sd']-v['sd']) for u, v in zip(a['windows'], b['windows'], strict=True)]
    return max(*changes, abs(a['contrast']-b['contrast']))


def diagnostics(cases, cfg):
    lookup = {(case['cutoff'], row['rate']): row
              for case in cases for row in case['series']}
    c, r = cfg['primary_cutoff'], cfg['primary_samples_per_period']
    primary = lookup[c, r]
    sd = [row['sd'] for row in primary['windows']]
    measures = dict(cutoff=delta(primary, lookup[max(cfg['cutoffs']), r]),
                    cadence=delta(primary, lookup[c, max(cfg['samples_per_period'])]),
                    late_window=abs(sd[-2]-sd[-1]))
    checks = {}
    for key, value in measures.items():
        limit = cfg['max_absolute_change'][key]
        checks[key] = dict(change=value, limit=limit, passed=bool(value <= limit))
    return dict(checks=checks, coarse_cutoff=delta(primary, lookup[min(cfg['cutoffs']), r]),
                coarse_rates={str(k): delta(primary, lookup[c, k])
                              for k in cfg['samples_per_period'] if k < r})


def simulate(freq, cfg, model):
    x = grid(cfg)
    drive = model['Om']
    cases = []
    for c in cfg['cutoffs']:
        h = clos_ed.hamiltonian(1, c, model['w'], model['eta1'], drive, freq)
        p, retained = clos_ed._thermal_weights(1, c, model['nbar'])
        z = propagate(h, p, x/drive)
        if not np.all(np.abs(z) <= 1+cfg['max_absolute_change']['direct_propagation']):
            raise ValueError('Invalid spin expectation')
        case = dict(cutoff=c, retained=retained, min_z=float(z.min()), max_z=float(z.max()))
        if c == cfg['primary_cutoff']:
            case['check'] = direct_check(h, p, drive, x, z, cfg)
            rate = cfg['primary_samples_per_period']
            stride = max(cfg['samples_per_period'])//rate
            case['blocks'] = blocks(z[::stride], cfg['length_periods'][0]*rate)
        case['series'] = [windows(z, k, cfg) for k in cfg['samples_per_period']]
        cases.append(case)
    return dict(detuning_MHz=freq, cases=cases, **diagnostics(cases, cfg))


def report():
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, model = inputs()
    data = [simulate(f, cfg, model) for f in cfg['detuning_MHz']]
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                protocol_commit='76949b5', protocol_sha256=PLAN_SHA,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                parameters={k: model[k] for k in ('N', 'w', 'Om', 'eta1', 'nbar')},
                settings=cfg, results=data)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
