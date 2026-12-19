# SPDX-License-Identifier: MIT
"""Independent sample-product replay of the 60-period residuals.

Construct a complex trace from real Laguerre lines, omitting the static
spin expectation. Half its squared modulus gives the difference terms,
half the real part of its square gives the sum terms. Check the reported
leaders by identity and value, without re-ranking. OpenAI Codex, 2026-12-18.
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
RESULTS = SCRIPT.parents[1]/'results'
sys.path.insert(0, str(SCRIPT.parent))
from spectral_check import lines

SOURCE = '545e62795c169c111a790060aae6820804a16b2cbb62e30391bc085553b9686b'
PAIRS = ((1, 2), (3, 4), (5, 6))


def product(samples, i, j, kind, center=True):
    """Single unordered term, signed in the variance at its own detuning."""
    a, b = samples[:, i], samples[:, j]
    if center:
        a, b = a-a.mean(), b-b.mean()
    if kind == 'difference':
        b = b.conj()
    elif kind != 'sum':
        raise ValueError('Unknown product')
    return np.dot(a, b).real / ((len(a)-1)*(2 if i == j else 1))


def groups(samples, selected, reference):
    """Split the variance with and without centering each line separately."""
    n = len(samples)
    z = samples.sum(axis=1)
    mean = samples.mean(axis=0)
    constant = np.vdot(samples[0], samples[0]).real/2
    rows, retained = [], []
    for center in (False, True):
        total = z-z.mean() if center else z
        diag = constant - (np.vdot(mean, mean).real/2 if center else 0.)
        diag *= n/(n-1)
        keep = sum(product(samples, i, j, 'difference', center) for i, j in selected)
        retained.append(keep)
        rows.append(dict(offset=diag-reference,
                         difference=np.vdot(total, total).real/(2*(n-1))-diag-keep,
                         sum=np.dot(total, total).real/(2*(n-1))))
    raw, centered = rows
    raw['mean'] = -n/(n-1)*z.real.mean()**2 + retained[0]-retained[1]
    return z.real.var(ddof=1), retained[1], raw, centered


def compare(case, source):
    cutoff, rate = case['cutoff'], case['rate']
    np.testing.assert_equal([cutoff, rate], [source['cutoff'], source['rate']])
    row = source['lengths'][0]
    starts = [r['peak_start'] for r in row['intervals']]
    starts.append(row['models']['restore_plus']['peak']['start'])
    np.testing.assert_equal([p['start'] for p in case['points']], starts)
    if row['length'] != 60 or len(starts) != 8:
        raise ValueError('Expected seven 60-period peaks and one false alarm')
    times = np.arange(60*rate)/rate
    errors, count, extra, flips = [], 0, 0, 0
    values = np.empty((2, len(starts), 2))

    def check(a, b):
        diff = abs(a-b)
        if not diff < 1e-8:
            raise ValueError(f'Sample-product mismatch at {cutoff}, {rate}: {a} versus {b}')
        errors.append(float(diff))

    for channel, (det, name) in enumerate(((0., 'zero'), (.7, 'plus'))):
        f, c, pairs = lines(cutoff, det)
        index = {tuple(p): k for k, p in enumerate(pairs)}
        selected = [(index[a], index[b]) for a in PAIRS for b in PAIRS if a < b] if det else []
        ref = source['reference_sd'][channel]**2
        for k, p in enumerate(case['points']):
            saved = p[name]
            samples = np.exp(2j*np.pi*np.outer(times+p['start'], f))
            samples *= 2*c
            variance, frozen, raw, centered = groups(samples, selected, ref)
            values[channel, k] = variance, ref+frozen
            for key, value in [('variance', variance), ('reference', ref), ('frozen', frozen)]:
                check(value, saved[key])
            for key, parts in [('raw', raw), ('centered', centered)]:
                check(ref+frozen+sum(parts.values()), variance)
                for label, value in parts.items():
                    check(value, saved[key][label])
            if det and k == 0:
                # The moduli of the six off-diagonal covariances do not
                # change under a shift of the start.
                four = samples[:, [index[t] for t in (*PAIRS, (7, 8))]]
                four -= four.mean(axis=0)
                cov = four.T @ four.conj()/(len(times)-1)
                mass = abs(cov[np.triu_indices(4, 1)]).sum()
                check(mass, case['six_mass'])
                check(np.sqrt(ref+mass)-source['reference_sd'][0], case['six_upper'])
            seen = set()
            for item in saved['leaders']:
                i, j = sorted(index[tuple(t)] for t in item['transitions'])
                kind = item['kind']
                if (kind, i, j) in seen or (kind == 'difference' and
                        (i == j or (i, j) in selected or (j, i) in selected)):
                    raise ValueError('Repeated, constant or retained leader')
                seen.add((kind, i, j))
                check(product(samples, i, j, kind), item['value'])
                count += 1
            for item in saved['flips']:
                i, j = [index[tuple(t)] for t in item['transitions']]
                value = product(samples, i, j, item['kind'])
                check(value, item['value'])
                check(np.sqrt(p['plus']['variance']-value*channel)
                      -np.sqrt(p['zero']['variance']-value*(1-channel)), item['without'])
                if (item['without'] > .001) == (p['d'] > .001):
                    raise ValueError('Reported change does not cross the band')
                flips += 1
            if det:
                extension = []
                for pair, item in zip(PAIRS, saved['extension'], strict=True):
                    i, j = index[pair], index[7, 8]
                    if item['kind'] != 'difference' or {tuple(t) for t in item['transitions']} != {pair, (7, 8)}:
                        raise ValueError('Different extension term')
                    value = product(samples, i, j, 'difference')
                    check(value, item['value'])
                    extension.append(value)
                    extra += 1
                check(np.sqrt(ref+frozen+sum(extension))-source['reference_sd'][0], p['six_only'])
                zero = np.sqrt(values[0, k, 0])
                check(np.sqrt(variance-extension[0])-zero, p['without_29'])
                check(np.sqrt(variance-sum(extension))-zero, p['without_three'])
            del samples

    zero, plus = np.sqrt(values)
    for k, p in enumerate(case['points']):
        d, proxy = plus[k]-zero[k]
        check(d, p['d'])
        check(proxy, p['proxy'])
        check(plus[k, 0]-zero[k, 1], p['restore_plus'])
        check(.001*(plus[k, 0]+zero[k, 0]), p['boundary'])
        for key, target in p['without'].items():
            channel = 'raw' if key in ('raw_offset', 'mean') else 'centered'
            part = {'raw_offset': 'offset', 'zero_beats': 'difference',
                    'plus_beats': 'difference'}.get(key, key)
            p0 = values[0, k, 0] - (0. if key == 'plus_beats' else p['zero'][channel][part])
            pp = values[1, k, 0] - (0. if key == 'zero_beats' else p['plus'][channel][part])
            check(np.sqrt(pp)-np.sqrt(p0), target)
        if (d > .001) != (k < 7):
            raise ValueError('Prior classifications changed')
    if plus[-1, 0]-zero[-1, 1] <= .001:
        raise ValueError('Expected a false alarm at the final position')
    return dict(cutoff=cutoff, rate=rate, starts=len(starts), leaders_checked=count,
                extension_checked=extra, flips_checked=flips, max_abs_error=max(errors))


def report():
    stamp, clock = datetime.now(timezone.utc).isoformat(), time.perf_counter()
    raw = (RESULTS/'residual/run.json').read_bytes()
    source = (RESULTS/'reversal/run.json').read_bytes()
    if sha256(source).hexdigest() != SOURCE:
        raise ValueError('Expected the signed three-beat audit')
    cases = [compare(a, b) for a, b in zip(json.loads(raw)['cases'],
                                           json.loads(source)['cases'], strict=True)]
    return dict(started_utc=stamp, elapsed_s=time.perf_counter()-clock,
                script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                run_sha256=sha256(raw).hexdigest(), source_sha256=SOURCE,
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                max_abs_error=max(c['max_abs_error'] for c in cases), cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
