# SPDX-License-Identifier: MIT
"""Reconstruct the archived effective dimensions of Clos et al. (2016).

With no arguments, evaluate the zero-detuning diagnostic. With a checkout
of iontrap-dynamics, check the pinned sweeps. See the accompanying lab note.
Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1. No MATLAB execution.
Prepared by OpenAI Codex for human review, 2026-12-18.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy
from scipy.linalg import expm

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
PIN = 'b7f1d7bea783d98119781ff2966b3939f9958346'
SOURCE = 'ergodic_band_matrix_2015_05_07.m'
SOURCE_HASH = 'cae30c598f509e3465c426c6bd7ec9d53c065b79b312f66c6febe0f867aa79bf'
CHAIN = '5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55'
JULY17 = [
    '2beb99c401a6d63e77003be6c8fb3694cf8e7b0c72eba51857ff9948c318b417',
    '0db6151124f30931b011aa99bab5136a7080a82e26e8d97684e001ee7cefae66',
    '3398ddc2582c7bd213a74db9a5d5d166a251f838b925e84e68181c1fe0933d62',
    '84e6fc702f2c84b05c2583c2f1d7a4134536c1b3f9c4f66618ca677eced5d348',
    '86b2a9adabc176d287f2e4c125e847a0b31305d41192e1f13f67902dd5053400',
]
# Figure, day, normalization over retained levels, normalized text digest.
OTHER = [
    (4, '04', True, '019ae3277fcdf10dd6ba39d7b03c58c57fd2a4c9f25987124896e868c97bff45'),
    (1, '10', True, 'b197ac6caa9359874b37207174c2f3fe81b6221fa3c8c454a248f58a4b965756'),
    (1, '30', False, 'a44f121b8a29afc07dca47be1c4c3b7634b599f083d467563ff6f896c3fc7bba')
]
LIMITS = [20, 20, 8, 4, 2]


def checked(path, digest):
    if sha256(path.read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
        raise ValueError(f'Unexpected file {path.name}')
    return path


def sweep(src, n, digest, fig=4, day='17'):
    directory = src / f'DP num res_fig_{fig}_2015_07_{day}'
    prefix = 'exp' if fig == 4 else 'theo'
    table = np.loadtxt(checked(directory / f'{prefix}_dim_N_{n}.dat', digest), skiprows=1)
    params = table[:, [2, 3, *range(5, 6+n)]]
    if not (np.all(params == params[0]) and params[0, 0] == n):
        raise ValueError('Unexpected parameter change')
    pairs = np.unique(table[:, [0, 4]], axis=0)
    if len(pairs) != len(table) or len(table) != (max(table[:, 0])+1)*len(np.unique(table[:, 4])):
        raise ValueError('Missing or duplicated (cutoff, detuning) pair')
    return table


def chain(n):
    if n <= 3:
        ratios = np.sqrt({1: [1], 2: [1, 3], 3: [1, 3, 29/5]}[n])
        amps = 1/np.sqrt({1: [1], 2: [2, 2], 3: [3, 2, 6]}[n])
        return ratios, amps
    checked(ROOT / 'numerics/chain.py', CHAIN)
    sys.path.insert(0, str(ROOT / 'numerics'))
    from chain import modes
    return modes(n, 0)


def dimension(nc, detunings, axial=.724, drive=.73, nb=(.8,), order=4,
              wavelength=279.63, renormalize=False):
    """Eq. (5) with spin up and independent thermal modes. Ordinary MHz.

    Each mode gets its own polynomial. order=None evaluates the full
    finite matrix exponential. No block or iterative truncation here.
    """
    n = len(nb)
    if nc < 0 or 2*(nc+1)**n > 1500:
        raise ValueError('Outside the dense replay range')
    ratios, amps = chain(n)
    eta = (2*np.pi*np.sqrt(2)/(wavelength*1e-9)
           * np.sqrt(1.05457173e-34/(2*25*1.66e-27*2*np.pi*axial*1e6)))
    k = np.arange(nc+1)
    a = np.diag(np.sqrt(k[1:]), 1)
    flip = np.array([[drive/2]])
    levels = np.zeros(1)
    p = np.ones(1)
    for r, b, occupation in zip(ratios, amps, nb, strict=True):
        x = eta*b/np.sqrt(r)*(a-a.T)
        if order is None:
            op = expm(x)
        else:
            op = sum(np.linalg.matrix_power(x, i)/factorial(i) for i in range(order+1))
        flip = np.kron(flip, op)
        levels = (levels[:, None]+axial*r*k).ravel()
        q = occupation/(1+occupation)
        denom = np.sum(q**(k if renormalize else np.arange(101)))
        p = np.kron(p, q**k/denom)
    values = []
    for det in detunings:
        # The carrier plus (P4 - I) gives the full P4 spin-flip block.
        h = np.block([[np.diag(levels+det), flip], [flip.T, np.diag(levels)]])
        up = np.linalg.eigh(h)[1][:len(levels)]
        values.append(p @ (1/np.sum((up*up)**2, axis=1)))
    return np.array(values)


def replay(table, maximum, **options):
    ref = table[table[:, 0] <= maximum]
    model = np.zeros(len(ref))
    for c in range(maximum+1):
        mask = ref[:, 0] == c
        row = ref[mask][0]
        model[mask] = dimension(c, ref[mask, 4], row[3], row[5], row[6:-1], **options)
    return model, ref[:, 1]


def score(model, target):
    delta = np.asarray(model)-target
    if not np.all(np.isfinite(delta)):
        raise ValueError('Nonfinite result')
    return dict(count=len(delta), within_half_last_digit=int(np.sum(abs(delta) < .0005)),
                rms=float(np.sqrt(np.mean(delta**2))), max_abs=float(max(abs(delta))))


def zero():
    return dict(p4=float(dimension(20, [0.])[0]),
                exp_same_settings=float(dimension(20, [0.], order=None)[0]),
                exp_previous_check=float(dimension(20, [0.], order=None, wavelength=279.65,
                                                   renormalize=True)[0]))


def report(src):
    checked(src / SOURCE, SOURCE_HASH)
    data = [sweep(src, n, h) for n, h in enumerate(JULY17, 1)]
    series = []
    allrows = []
    for table, limit in zip(data, LIMITS, strict=True):
        model, ref = replay(table, limit)
        np.testing.assert_allclose(model, ref, rtol=0, atol=.0005)
        series.append(dict(N=int(table[0, 2]), tested_nc_max=limit, raw_rows=len(table),
                           largest_matrix=2*(limit+1)**int(table[0, 2]), **score(model, ref)))
        allrows.append(np.column_stack((model, ref)))
    combined = score(*np.vstack(allrows).T)
    variants = {}
    for key, args in [('P4', {}), ('P4_27965', dict(wavelength=279.65)),
                      ('P4_normalized', dict(renormalize=True)), ('exponential', dict(order=None))]:
        pairs = np.vstack([np.column_stack(replay(a, 2, **args)) for a in data])
        variants[key] = score(*pairs.T)

    other = []
    for fig, day, norm, digest in OTHER:
        table = sweep(src, 1, digest, fig, day)
        pred, ref = replay(table, 20, renormalize=norm)
        np.testing.assert_allclose(pred, ref, rtol=0, atol=.0005)
        other.append(dict(figure=fig, day=day, denominator='0:nc' if norm else '0:100',
                          selected=score(pred, ref),
                          alternative=score(*replay(table, 20, renormalize=not norm))))

    end = data[0][data[0][:, 0] == 20]
    det = end[:, 4]
    p4 = dimension(20, det)
    full = dimension(20, det, order=None)
    higher = dimension(40, det, order=None)
    sensitivity = dict(
        P4=score(p4, end[:, 1]), exp20=score(full, end[:, 1]),
        exp40_vs_exp20_max=float(max(abs(higher-full))),
        P4_vs_exp20_max=float(max(abs(p4-full))),
        largest_change_MHz=float(det[np.argmax(abs(p4-full))]),
        exp_all_cutoffs=score(*replay(data[0], 20, order=None)),
        columns=['detuning_MHz', 'archived_nc20', 'P4_nc20', 'exp_nc20', 'exp_nc40'],
        rows=np.column_stack((det, end[:, 1], p4, full, higher)).tolist())
    return dict(source_revision=PIN, source_sha256_lf=SOURCE_HASH, july17=series,
                combined=combined, controls_nc_0_to_2=variants,
                independent_one_ion_tables=other, one_ion=sensitivity)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dynamics_checkout', type=Path, nargs='?')
    args = parser.parse_args()
    clock = time.perf_counter()
    result = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  zero_MHz_nc20=zero())
    if args.dynamics_checkout:
        result.update(report(args.dynamics_checkout / 'legacy' / 'clos 2016 prl'))
    result['elapsed_s'] = time.perf_counter()-clock
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
