# SPDX-License-Identifier: MIT
"""Start-phase audit for the one-ion comparison at 60 and 72 periods.

Protocol 2d7a7ec. OpenAI Codex, 2026-12-18, for human review.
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
import windows
from windows_check import real_trace
from spectral import transitions

PLAN = ROOT/'notes/2026-12-18-phase-plan.md'
PLAN_SHA = '752dec05bfebee49d941f2208e30a19dd01e048642ce22d3c29e80ab9d1e1fa7'


def inputs():
    if sha256(PLAN.read_bytes()).hexdigest() != PLAN_SHA:
        raise ValueError('Different start-phase protocol')
    manifest = PLAN.read_text().split('```sha256\n')[1].split('```')[0]
    for line in manifest.splitlines():
        digest, name = line.split('  ')
        if sha256((ROOT/name).read_bytes().replace(b'\r\n', b'\n')).hexdigest() != digest:
            raise ValueError(f'Protocol input differs: {name}')
    cfg = json.loads((ROOT/'experiments/protocols/phase.json').read_bytes())
    model = json.loads((ROOT/'numerics/params/fig2_N1_dense.json').read_bytes())
    prior = [json.loads((ROOT/f'results/forecast/{name}.json').read_bytes())['cases']
             for name in ('predictions', 'scores', 'miss')]
    lookup = {(a['cutoff'], a['rate']): (a, b, c) for a, b, c in zip(*prior, strict=True)}
    return cfg, model, lookup


def propagate(cfg, model, cutoff):
    """Sample both bases once per cutoff on a grid fine enough for all shifts."""
    q = max(cfg['start_divisions'])
    x = cfg['first_start']+np.arange(q*cfg['reference'])/q
    engine = windows.clos_ed
    p, _ = engine._thermal_weights(1, cutoff, model['nbar'])
    signals, real, complex_basis = [], [], []
    for det in cfg['detuning_MHz']:
        h = engine.hamiltonian(1, cutoff, model['w'], model['eta1'], model['Om'], det)
        s = transitions(h, p, model['Om'], cfg['max_omitted_spin'])
        span = np.ptp(np.linalg.eigvalsh(h))/model['Om']
        signals.append((s, float(span)))
        real.append(real_trace(cutoff, det, x))
        complex_basis.append(windows.propagate(h, p, x/model['Om']))
    if any(not np.all(np.abs(z) <= 1+cfg['tolerance']) for z in real+complex_basis):
        raise ValueError('Invalid spin expectation')
    return real, complex_basis, signals


def sliding(z, q, rate, length, reverse=False):
    """Sample SD for every fine start, including the final complete interval.

    Each residue modulo q/rate is a different clock with the *same*
    within-window rate. For the second propagation accumulate from the end.
    """
    if not 0 < rate <= q or q % rate or len(z) % q or not 1 <= length <= len(z)//q:
        raise ValueError('Incompatible rate, clock or length')
    stride, n = q//rate, rate*length
    if n < 2:
        raise ValueError('Need at least two samples')
    out = np.empty(len(z)-length*q+1)
    for offset in range(stride):
        x = z[offset::stride]
        if reverse:
            x = x[::-1]

        def totals(values):
            prefix = np.empty(len(values)+1, dtype=np.float64 if reverse else np.longdouble)
            prefix[0] = 0
            np.cumsum(values, dtype=prefix.dtype, out=prefix[1:])
            return prefix[n:]-prefix[:-n]

        ss = totals(x*x)-totals(x)**2/n
        if not np.all(np.isfinite(ss)) or np.min(ss) < -1e-8:
            raise ValueError('Invalid sum of squares')
        sd = np.sqrt(np.maximum(0, ss)/(n-1))
        # The final admissible start belongs only to residue zero.
        view = out[offset::stride]
        view[:] = (sd[::-1] if reverse else sd)[:len(view)]
    return out


def runs(mask):
    """Inclusive index pairs. Never join the ends or split at cell boundaries."""
    change = np.diff(np.r_[False, mask, False].astype(np.int8))
    return list(zip(np.flatnonzero(change == 1), np.flatnonzero(change == -1)-1, strict=True))


def counts(d, band):
    if not len(d) or not np.isfinite(band) or band < 0 or not np.all(np.isfinite(d)):
        raise ValueError('Invalid differences or band')
    return dict(total=len(d), positive=int(np.count_nonzero(d > band)), tied=int(np.count_nonzero(abs(d) <= band)))


def peak(d, first, q):
    idx = int(np.argmax(d))
    return dict(start=first+idx/q, d=float(d[idx]))


def by_phase(d, q, band):
    """Phase fractions on the half-open domain and separate right endpoint."""
    if len(d) < q+1 or (len(d)-1) % q:
        raise ValueError('Incomplete equal-weight phase cells')
    cells = d[:-1].reshape(-1, q)
    totals = (cells > band).sum(axis=0)
    return dict(anchors=len(cells), counts=totals.tolist(),
                fewer_equal_more=[int(np.count_nonzero(m)) for m in
                                  (totals < totals[0], totals == totals[0], totals > totals[0])],
                integer_fraction=float(totals[0]/len(cells)),
                pooled_fraction=float(totals.mean()/len(cells)),
                endpoint_d=float(d[-1]))


def summarize(cfg, length, d):
    q = max(cfg['start_divisions'])
    first, band = cfg['first_start'], cfg['band']
    lo, hi = cfg['known_region_60']
    fine = runs(d > band)
    hits = np.zeros(q, int)
    catalog = []
    for i, j in fine:
        a, b = first+int(i)/q, first+int(j)/q
        hits[np.unique(np.arange(i, j+1) % q)] += 1
        catalog.append(dict(first=a, last=b, samples=int(j-i+1),
                            peak=peak(d[i:j+1], a, q), integer_hit=bool((-i) % q <= j-i),
                            prior_region=bool(length == 60 and b >= lo and a <= hi)))
    if sum(t['samples'] for t in catalog) != np.count_nonzero(d > band):
        raise ValueError('Inconsistent interval endpoints')
    levels = []
    for k in cfg['start_divisions']:
        step = q//k
        z = d[::step]
        caught = sum(int((-i) % step <= j-i) for i, j in fine)
        levels.append(dict(divisions=k, **counts(z[:-1], band), apparent_runs=len(runs(z > band)),
                           fine_runs_hit=caught, peak=peak(z, first, k)))
    trim = q*((max(cfg['lengths'])-length)//2)
    matched = d[trim:len(d)-trim]
    sensitivity = []
    for b in cfg['other_bands']:
        grid = runs(d > b)
        sensitivity.append(dict(band=b, integer=counts(d[:-1:q], b), dense=counts(d[:-1], b),
                                runs=len(grid), runs_hit=sum(int((-i) % q <= j-i) for i, j in grid)))
    outside = [run for run in catalog if not run['prior_region']]
    return dict(length=length, grids=levels, full=by_phase(d, q, band),
                outside_prior_runs=len(outside), outside_prior_samples=sum(t['samples'] for t in outside),
                matched=by_phase(matched, q, band), runs=catalog, phase_run_hits=hits.tolist(),
                phase_maxima=d[:-1].reshape(-1, q).max(axis=0).tolist(),
                sensitivity=sensitivity)


def prior_check(cfg, length, rate, d, ref, prior):
    if prior is None:
        return None
    original, scored, local = prior
    q = max(cfg['start_divisions'])
    offset = (max(cfg['lengths'])-length)//2
    old, = (r for r in scored['lengths'] if r['length'] == length)
    matched = d[offset*q:len(d)-offset*q:q]
    observed = counts(matched, cfg['band'])
    totals = np.sum(old['classes']['matrix'], axis=1)
    if observed != dict(total=int(sum(totals)), positive=int(totals[2]), tied=int(totals[1])):
        raise ValueError('Prior classifications disagree')
    error = float(max(abs(ref-original['reference_sd'])))
    if length == 60:
        x, known, _ = np.array(local['neighbors']).T
        indices = np.rint((x-cfg['first_start'])*q).astype(int)
        error = max(error, float(max(abs(d[indices]-known))))
    if not error < cfg['tolerance'] or rate != local['rate']:
        raise ValueError('Prior sample or reference mismatch')
    return dict(matched_counts=observed, max_error=error)


def verify(cfg, rate, length, real, sd, other):
    """Check all labels and direct slices at all grid peaks and run edges."""
    q = max(cfg['start_divisions'])
    d, replay = sd[1]-sd[0], other[1]-other[0]
    errors = np.max(np.abs(np.vstack([sd-other, d-replay])), axis=1)
    if not np.all(errors < cfg['tolerance']):
        raise ValueError('Independent rolling SD mismatch')
    indices = {0, len(d)-1}
    for band in [cfg['band']]+cfg['other_bands']:
        np.testing.assert_array_equal(d > band, replay > band)
        np.testing.assert_array_equal(d < -band, replay < -band)
        for i, j in runs(d > band):
            indices.update((i, j, i+np.argmax(d[i:j+1]), max(i-1, 0), min(j+1, len(d)-1)))
    for k in cfg['start_divisions']:
        step = q//k
        indices.update([step*np.argmax(d[::step]), step*np.argmin(d[::step])])
    error = max(abs(z[i:i+length*q:q//rate].std(ddof=1)-col[i])
                for i in indices for z, col in zip(real, sd, strict=True))
    if not error < cfg['tolerance']:
        raise ValueError('Direct slice disagreement')
    return dict(checked_pairs=len(d), max_error_zero_positive_difference=errors.tolist(),
                direct_positions=len(indices), max_direct_error=float(error))


def evaluate(cfg, rate, length, real, other, ref, prior):
    q = max(cfg['start_divisions'])
    sd = np.array([sliding(z, q, rate, length) for z in real])
    second = np.array([sliding(z, q, rate, length, reverse=True) for z in other])
    verification = verify(cfg, rate, length, real, sd, second)
    d = sd[1]-sd[0]
    result = summarize(cfg, length, d)
    result['verification'] = verification
    result['prior'] = prior_check(cfg, length, rate, d, ref, prior)
    return result, sd


def report():
    import phase_bound
    start = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    cfg, model, prior = inputs()
    q = max(cfg['start_divisions'])
    cases = []
    for cutoff in cfg['cutoffs']:
        real, other, spectra = propagate(cfg, model, cutoff)
        for rate in cfg['rates']:
            ref = np.array([s[::q//rate].std(ddof=1) for s in real+other]).reshape(2, 2)
            if (not np.all(ref[:, 1]-ref[:, 0] < -cfg['band'])
                    or not max(abs(ref[1]-ref[0])) < cfg['tolerance']):
                raise ValueError('Long reference mismatch')
            rows = []
            for length in cfg['lengths']:
                row, sd = evaluate(cfg, rate, length, real, other, ref[0], prior.get((cutoff, rate)))
                row['bounds'] = phase_bound.check(cfg, spectra, rate, length, sd)
                rows.append(row)
            cases.append(dict(cutoff=cutoff, rate=rate, reference_sd=ref[0].tolist(), lengths=rows))
    return dict(started_utc=start, elapsed_s=time.perf_counter()-clock,
                protocol_commit='2d7a7ec', protocol_sha256=PLAN_SHA,
                scripts={p.name: sha256(p.read_bytes()).hexdigest()
                         for p in (SCRIPT, Path(phase_bound.__file__))},
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                settings=cfg, cases=cases)


if __name__ == '__main__':
    print(json.dumps(report(), indent=2, allow_nan=False))
