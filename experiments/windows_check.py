# SPDX-License-Identifier: MIT
"""Rebuild the one-ion calculation in a real Fock basis, OpenAI Codex, 2026-12-18.

No model functions are shared with windows.py. The independent settings
below follow the frozen plan. Check all 180 cells of the saved run.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy
from scipy.linalg import expm

HERE = Path(__file__).resolve()
RUN = HERE.parents[1]/'results/windows/run.json'


def real_trace(cutoff, detuning, x):
    # Rephase Fock levels by i**n. In this basis D is real orthogonal
    # before projection. Evaluate spin down instead of sigma_z directly.
    n = cutoff+1
    a = np.diag(np.sqrt(np.arange(1, n+30)), 1)
    displacement = expm(.54*(a.T-a))[:n, :n]
    h = .724*np.kron(np.eye(2), np.diag(np.arange(n)))
    h += (detuning/2)*np.kron(np.diag([1., -1.]), np.eye(n))
    h[:n, n:] = .365*displacement
    h[n:, :n] = .365*displacement.T
    weights = (4/9)**np.arange(n)
    e, v = np.linalg.eigh(h)
    up, down = v[:n], v[n:]
    c = ((up.T*(weights/weights.sum())) @ up)*(down.T @ down)
    result = np.empty_like(x, dtype=float)
    for i in range(0, len(x), 4096):
        sl = slice(i, i+4096)
        phi = np.outer(2*np.pi*x[sl]/.73, e)
        co, si = np.cos(phi), np.sin(phi)
        result[sl] = 1-2*((co @ c)*co+(si @ c)*si).sum(axis=1)
    return result


def compare(run):
    diff, blocks = [], []
    x = 1+np.arange(3072*128)/128
    for d, group in zip((0., .7, 1.4), run['results'], strict=True):
        if group['detuning_MHz'] != d:
            raise ValueError('Detuning mismatch')
        for nc, case in zip((20, 30, 40), group['cases'], strict=True):
            if case['cutoff'] != nc:
                raise ValueError('Cutoff mismatch')
            z = real_trace(nc, d, x)
            if nc == 30:
                sd = z[::2].reshape(256, 768).std(axis=1, ddof=1)
                b = case['blocks']
                if np.sum(sd < sd[0]) != b['strictly_below_first']:
                    raise ValueError('Unexpected block rank')
                q = np.percentile(sd, [0, 10, 50, 90, 100])
                blocks.append(abs(q-b['min_p10_p50_p90_max']))
            for rate, series in zip((16, 32, 64, 128), case['series'], strict=True):
                if rate != series['rate']:
                    raise ValueError('Sampling rate mismatch')
                for length, row in zip((12, 48, 192, 768, 3072), series['windows'], strict=True):
                    samples = z[:128*length:128//rate]
                    if (row['periods'], row['count']) != (length, len(samples)):
                        raise ValueError('Window mismatch')
                    expected = np.array([samples.mean(), samples.std(ddof=1), samples.std()])
                    diff.append(abs(expected-[row['mean'], row['sd'], row['sd0']]))
    worst = np.max(diff, axis=0)
    if not (np.max(worst) < 1e-8 and np.max(blocks) < 1e-8):
        raise ValueError('Independent replay discrepancy')
    return dict(cells=len(diff), max_abs_mean_sd_sd0=worst.tolist(),
                max_abs_block_quantile=float(np.max(blocks)), matching_block_ranks=len(blocks))


if __name__ == '__main__':
    start = time.perf_counter()
    report = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  run_sha256=sha256(RUN.read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    report.update(compare(json.loads(RUN.read_bytes())))
    report['elapsed_s'] = time.perf_counter()-start
    print(json.dumps(report, indent=2, allow_nan=False))
