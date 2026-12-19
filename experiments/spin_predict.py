# SPDX-License-Identifier: MIT
"""Two-ion information pilot. The forecast stage never evaluates held-out late times."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh, eigvalsh
from scipy.special import entr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'explorer'))
from presets import preset
from reference import reference, clos_ed

DESIGN = ROOT / 'experiments/protocols/spin_prediction.json'
PLAN = json.loads(DESIGN.read_bytes())
OUT = ROOT / 'results/spin-prediction'
LOCK = OUT / 'forecasts.json'


def require(ok, message):
    if not ok:
        raise ValueError(message)


def write_new(path, data):
    text = json.dumps(data, indent=2, allow_nan=False) + '\n'
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('x') as out:
        out.write(text)


def grid(window, rate):
    start, stop = PLAN['periods'][window]
    return np.arange(start * rate, stop * rate) / rate


def thermal(occ, q):
    a, b = [np.power(n / (1 + n), np.arange(q)) / (1 + n) for n in occ]
    weights = np.kron(a, b)
    retained = weights.sum()
    weights /= retained
    require(abs(weights.sum()-1) < 1e-10, 'thermal normalization')
    return weights, float(retained)


def spectrum(det, nc):
    """Use a real gauge. Local Fock phases do not change reduced entropies."""
    cfg = preset(2)
    w = np.array(cfg['omega'])
    h = clos_ed.hamiltonian(2, nc, w, 1, cfg['drive'], det,
                           weights=cfg['eta'] * np.sqrt(w/w[0]))
    phase = 1j ** np.arange(nc+1)
    g = np.tile(np.kron(phase, phase), 2)
    h = g[:, None] * h * g.conj()
    require(np.max(np.abs(h.imag)) < 1e-11, 'real gauge')
    e, v = eigh(h.real)
    require(np.min(np.diff(e)) > 1e-10, 'energy degeneracy')
    return 2*np.pi*(e-e[0])/cfg['drive'], v


def entropy(rho):
    p = eigvalsh(rho, check_finite=False)
    require(p.min() >= -1e-10 and abs(p.sum()-1) < 1e-10, 'reduced spectrum')
    return float(entr(np.maximum(p, 0)).sum()/np.log(2))


def early(e, v, p, q, rate):
    """Unsummed spin z, MI spoke sum and total spin–bath MI at early times."""
    d = q*q
    full = entr(p).sum()/np.log(2)
    initial = v[:d].T * np.sqrt(p)
    rows = []
    for x in grid('early', rate):
        psi = v @ (np.exp(-1j*e*x)[:, None] * initial)
        rho = psi @ psi.conj().T
        spin = rho.reshape(2, d, 2, d).trace(axis1=1, axis2=3)
        bath = rho[:d,:d] + rho[d:,d:]
        s = entropy(spin)
        total = s + entropy(bath) - full
        joint = rho.reshape(2,q,q,2,q,q)
        spoke_sum = 0.
        for axis in (1, 2):
            pair = joint.trace(axis1=axis, axis2=axis+3)
            mode = pair.trace(axis1=0, axis2=2)
            spoke_sum += s + entropy(mode) - entropy(pair.reshape(2*q, 2*q))
        rows.append([2*spin[0,0].real-1, spoke_sum, total])
    arr = np.array(rows)
    require(np.isfinite(arr).all() and np.max(np.abs(arr[:,0])) <= 1+1e-9, 'early')
    return arr


def late(e, v, p, rate):
    """Spectral expectation on late grid. No mixed-state diagonals omitted."""
    up = v[:len(p)]
    c = (up.T @ (p[:,None] * up)) * (up.T @ up)
    phase = np.exp(-1j * np.outer(grid('late', rate), e))
    z = 2*np.sum((phase @ c) * phase.conj(), axis=1).real - 1
    require(np.isfinite(z).all() and np.max(np.abs(z)) <= 1+1e-9, 'late')
    return z


def check_early(det, occ, nc, arr, rate, deff, retained):
    """Separate complex reference at both ends of the nested early grid."""
    a, b = PLAN['periods']['early']
    cfg = dict(preset(2), nbar=occ, det=det, nc=nc, cycles=b, steps=b*rate+1)
    ref = reference(cfg, [a*rate, b*rate-1])
    target = [[f['z'], sum(f['mi'][:2]), f['total']] for f in ref['frames']]
    err = max(abs(ref['deff']-deff), abs(ref['retained']-retained),
              np.max(np.abs(arr[[0,-1]]-target)))
    require(err <= 1e-8, 'complex early check')
    return float(err)


def groups(nc):
    return {name: r for name, (cut, r) in PLAN['variants'].items() if cut == nc}


def tasks(split):
    return [(split, det, nc) for det in PLAN[split]['detuning_MHz']
            for nc in sorted({v[0] for v in PLAN['variants'].values()})]


def forecast_block(task):
    split, det, nc = task
    require(split in ('training', 'test'), 'split')
    e, v = spectrum(det, nc)
    rates = groups(nc)
    fast = max(rates.values())
    rows = []
    for occ in PLAN[split]['occupations']:
        p, retained = thermal(occ, nc+1)
        deff = float(p @ (1 / (v[:len(p)]**4).sum(axis=1)))
        samples = early(e, v, p, nc+1, fast)
        err = check_early(det, occ, nc, samples, fast, deff, retained)
        if split == 'training':
            target = late(e, v, p, fast)
        for variant, rate in rates.items():
            require(fast % rate == 0, 'non-nested grid')
            stride = fast // rate
            z, w, joint = samples[::stride].T
            require(joint.sum() > 1e-9, 'unresolved ratio')
            row = dict(variant=variant, detuning=det, nbar=occ,
                       imbalance=occ[0]-occ[1], retained=retained, D=deff,
                       logD=float(np.log(deff)), early_sd=float(z.std(ddof=1)),
                       R=float(w.sum()/joint.sum()), mean_W=float(w.mean()),
                       mean_B=float(joint.mean()), check_error=err)
            if split == 'training':
                row['target'] = float(target[::stride].std(ddof=1))
            rows.append(row)
    return rows


def fit(train, test, features):
    def matrix(rows):
        return np.array([[r[f] for f in features] for r in rows])
    x = matrix(train)
    center, sd = x.mean(axis=0), x.std(axis=0)
    require(np.all(sd > 0), 'constant feature')
    x = (x-center)/sd
    y = np.array([r['target'] for r in train])
    slopes = np.linalg.solve(x.T @ x + PLAN['ridge_penalty']*np.eye(len(features)),
                             x.T @ (y-y.mean()))
    prediction = (matrix(test)-center)/sd @ slopes + y.mean()
    return dict(features=features, center=center.tolist(), scale=sd.tolist(),
                slopes=slopes.tolist(), intercept=float(y.mean())), prediction


def forecast(jobs):
    require(not LOCK.exists(), 'forecast already exists')
    rows = {}
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for split in ('training', 'test'):
            rows[split] = [r for block in pool.map(forecast_block, tasks(split)) for r in block]
            print(split, len(rows[split]), 'rows including controls', flush=True)
    fits = {}
    for variant in PLAN['variants']:
        train, test = [[r for r in table if r['variant']==variant] for table in rows.values()]
        require(len(train)==32 and len(test)==16 and all('target' not in r for r in test),
                'training and test partition')
        fits[variant] = {}
        for label, features in PLAN['features'].items():
            fits[variant][label], pred = fit(train, test, features)
            for r, value in zip(test, pred, strict=True):
                r.setdefault('predictions', {})[label] = float(value)
    write_new(LOCK, dict(protocol_sha256=sha256(DESIGN.read_bytes()).hexdigest(),
                         models=fits, **rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    forecast(parser.parse_args().jobs)
