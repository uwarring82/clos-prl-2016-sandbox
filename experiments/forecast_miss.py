# SPDX-License-Identifier: MIT
"""Exploratory audit of the single missed positive at 60 periods.

Use the original two SDs to split the error in spin units. Evaluate
nearby starts at a common 1/64-period spacing. OpenAI Codex, 2026-12-18.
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
from forecast_score import frozen, RECORD, ROOT
from forecast import starts
from windows_check import real_trace


def audit(cfg, case, scores):
    rate, cutoff = case['rate'], case['cutoff']
    if (rate, cutoff) != (scores['rate'], scores['cutoff']) or rate % 64:
        raise ValueError('Different setting or non-nested cadence')
    length = 60
    row, = (r for r in case['predictions'] if r['length'] == length)
    actual, = (r for r in scores['lengths'] if r['length'] == length)
    if actual['classes']['misses'] != 1 or actual['classes']['hits'] != 0:
        raise ValueError('Review the 60-period counts')
    u = starts(cfg, length)
    x = 1+np.arange(rate*cfg['reference'])/rate
    traces = [real_trace(cutoff, f, x) for f in cfg['detuning_MHz']]

    def sd(starts):
        idx = np.rint(rate*(starts-1)).astype(int)
        if min(idx) < 0 or max(idx)+rate*length > len(x):
            raise ValueError('Start outside trace')
        return np.array([[s[i:i+rate*length].std(ddof=1) for i in idx] for s in traces])

    zero, plus = sd(u)
    band = cfg['tie_band_sd']
    missed, = u[plus-zero > band]
    near = missed+np.arange(-64, 65)/64
    zero, plus = sd(near)
    p = sum((complex(*term['coefficient'])*np.exp(2j*np.pi*term['frequency']*near)).real
            for term in row['terms'])
    s0, s1 = case['reference_sd']
    proxy_plus = np.sqrt(s1**2+p)
    proxy = proxy_plus-s0
    d = plus-zero
    if not (proxy[64] < -band and d[64] > band):
        raise ValueError('Check the reported miss')
    return dict(cutoff=cutoff, rate=rate, start=int(missed), anchor=int(missed-u[0]+1),
                full_sd=[float(zero[64]), float(plus[64])], proxy_sd=[s0, float(proxy_plus[64])],
                actual=float(d[64]), predicted=float(proxy[64]),
                correction_positive=float(plus[64]-proxy_plus[64]),
                correction_zero=float(s0-zero[64]), neighbor_positives=int(sum(d > band)),
                neighbor_proxy_positives=int(sum(proxy > band)),
                columns=['start', 'full', 'proxy'],
                neighbors=np.column_stack((near, d, proxy)).tolist())


if __name__ == '__main__':
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, cases = frozen()
    data = (ROOT/'results/forecast/scores.json').read_bytes()
    scores = json.loads(data)
    if scores['predictions_sha256'] != sha256(RECORD.read_bytes()).hexdigest():
        raise ValueError('Predictions changed')
    rows = [audit(cfg, c, r) for c, r in zip(cases, scores['cases'], strict=True)]
    print(json.dumps(dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                          script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                          scores_sha256=sha256(data).hexdigest(),
                          exploratory=True, cases=rows), indent=2, allow_nan=False))
