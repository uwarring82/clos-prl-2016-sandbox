# SPDX-License-Identifier: MIT
"""Freeze two sets of signal lines from static Hamiltonians.

This program never evaluates an observation time. OpenAI Codex, 2026-12-18.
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
import spectral as sp
from windows import clos_ed

CONFIG = ROOT/'experiments/protocols/transfer.json'
PARAMS = ROOT/'numerics/params/fig2_N1_dense.json'
FOLDER = ROOT/'results/transfer'


def select(s, budgets):
    """Rank the thermal expectation's signal lines, independently by detuning."""
    i, j = s.indices.T
    order = np.lexsort((j, i, s.f, -abs(s.c)))
    if (max(budgets) > len(order) or min(budgets) < 1 or not np.all(s.f > 0)
            or s.omitted != 0 or not np.all(np.isfinite(s.c))):
        raise ValueError('Expected full positive-gap spectrum and valid budgets')
    power = np.abs(s.c[order])**2
    fraction = np.cumsum(power)/power.sum()
    return dict(total_pairs=s.total, n_nonzero=int(np.count_nonzero(power)),
                fractions={str(k): float(fraction[k-1]) for k in budgets},
                line_columns=['i', 'j', 'cycles_per_period', 'real', 'imag'],
                lines=[[int(i[t]), int(j[t]), float(s.f[t]), float(s.c[t].real),
                        float(s.c[t].imag)] for t in order[:max(budgets)]])


def unpack(entry, k):
    data = np.array(entry['lines'][:k])
    if data.shape != (k, 5) or k < 1:
        raise ValueError('Incomplete line record')
    return sp.Spectrum(data[:, 2], data[:, 3]+1j*data[:, 4],
                       data[:, :2].astype(int), 0., k)


def envelope(lines, rate, length):
    """Start-independent interval enclosing variance of the retained lines."""
    f, c = lines.f, lines.c
    n = rate*length
    diagonal = 2*n/(n-1)*sum(abs(c)**2*(1-abs(sp.kernel(f, rate, length))**2))
    mass = 0.
    for kind in ('difference', 'sum'):
        i, j = np.triu_indices(len(f), int(kind == 'difference'))
        _, coef = sp.sinusoid(lines, i, j, kind, rate, length)
        mass += sum(abs(coef))
    return dict(diagonal=float(diagonal), amplitude_sum=float(mass),
                low=float(max(diagonal-mass, 0.)), high=float(diagonal+mass))


def report():
    stamp, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    cfg, params = (json.loads(p.read_bytes()) for p in (CONFIG, PARAMS))
    old, _ = fs.frozen()
    if any(old[key] != cfg[key] for key in ('cutoff_rate', 'detuning_MHz')):
        raise ValueError('Different baseline settings')
    budgets, spectra, bounds = cfg['budgets'], [], []
    for cutoff in sorted({c for c, _ in cfg['cutoff_rate']}):
        p, _ = clos_ed._thermal_weights(1, cutoff, params['nbar'])
        sides = []
        for det in cfg['detuning_MHz']:
            h = clos_ed.hamiltonian(1, cutoff, params['w'], params['eta1'], params['Om'], det)
            lines = sp.transitions(h, p, params['Om'], 0.)
            sides.append(select(lines, budgets))
        spectra.append(dict(cutoff=cutoff, channels=sides))
        for c, r in cfg['cutoff_rate']:
            if c != cutoff:
                continue
            for length in cfg['lengths']:
                for k in budgets:
                    z, a = [envelope(unpack(side, k), r, length) for side in sides]
                    bounds.append(dict(cutoff=c, rate=r, length=length, k=k, zero=z, plus=a,
                                       upper=float(np.sqrt(a['high'])-np.sqrt(z['low']))))
    chosen = min(k for k in budgets if all(side['fractions'][str(k)] >= cfg['power_target']
                 for case in spectra for side in case['channels']))
    if chosen != cfg['primary_k']:
        raise ValueError('The fixed primary selection is inconsistent')
    return dict(started_utc=stamp, elapsed_s=time.perf_counter()-clock,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                baseline_sha256=sha256(fs.RECORD.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                settings=cfg, spectra=spectra, bounds=bounds)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
