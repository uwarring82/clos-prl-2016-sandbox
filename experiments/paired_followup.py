# SPDX-License-Identifier: MIT
"""Exploratory follow-up after the paired counts. OpenAI Codex, 2026-12-18.

Locate the rare positive 48-period windows and check all integer starts
at both fine cutoffs and cadences. Compute SDs by independent direct slices.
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
sys.path.insert(0, str(SCRIPT.parent))
from paired import inputs, ROOT, counts
from windows_check import real_trace


def differences(traces, rate, length):
    """Row k begins at x = 1 + k. No padding or wraparound."""
    columns = []
    for z in traces:
        cols = [z[i:i+rate*length].std(ddof=1)
                for i in range(0, len(z)-rate*length+1, rate)]
        columns.append(np.array(cols))
    return columns[1]-columns[0]


def report():
    clock = time.perf_counter()
    start = datetime.now(timezone.utc).isoformat()
    cfg, parent, _, _ = inputs()
    path = ROOT/'results/paired/run.json'
    run = json.loads(path.read_bytes())
    if cfg != run['settings'] or run['protocol_commit'] != '59fb6fe':
        raise ValueError('Different source study')
    x = 1+np.arange(3072*128)/128
    band = cfg['tie_band']
    cases, ranges = [], []
    for c in (30, 40):
        fine = [real_trace(c, f, x) for f in (0., .7)]
        if not np.all(np.abs(fine) <= 1+cfg['verification_tolerance']):
            raise ValueError('Invalid spin expectation')
        for rate in (64, 128):
            stride = 128//rate
            sampled = [z[::stride] for z in fine]
            d = differences(sampled, rate, 48)
            cases.append(dict(cutoff=c, rate=rate, counts=counts(d, band),
                              above_band=[[int(i+1), float(d[i])] for i in np.flatnonzero(d > band)],
                              other_bands=[dict(band=b, **counts(d, b)) for b in cfg['other_bands']]))
            if (c, rate) == (parent['primary_cutoff'], parent['primary_samples_per_period']):
                for group in run['durations']:
                    length = group['length']
                    values = d if length == 48 else differences(sampled, rate, length)
                    if counts(values, band) != group['integer_starts']:
                        raise ValueError('Integer-start counts disagree')
                    ranges.append(dict(length=length, minimum=float(values.min()),
                                       maximum=float(values.max()),
                                       median=float(np.median(values))))
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                run_sha256=sha256(path.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                exploratory=True, length=48, cases=cases, ranges=ranges)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
