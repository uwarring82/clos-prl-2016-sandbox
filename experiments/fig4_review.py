# SPDX-License-Identifier: MIT
"""Independent review of Fig. 4, PRs #6 and #7. OpenAI Codex, 2026-12-18.

Use public July sweeps and the authors' PDF. No imports from the original
analysis. In offline tests, the regression can also use archived symbols.
"""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from hashlib import sha256
import io
import json
import math
from pathlib import Path
import platform
import time

import numpy as np

SCRIPT = Path(__file__).resolve()
RESULTS = SCRIPT.parents[1] / 'results'


def checked(path, digest, text=False):
    data = path.read_bytes()
    if text:
        data = data.replace(b'\r\n', b'\n')
    if sha256(data).hexdigest() != digest:
        raise ValueError(f'Input digest mismatch for {path.name}')
    return data


def fraction(nb, c, root):
    """Explicit one-mode sums, then a product, avoiding a large tensor."""
    limit = 50 if len(nb) == 5 else 100
    def retained(mean):
        q = mean/(1+mean)
        if root:
            a = [math.sqrt((1-q)*q**k) for k in range(limit+1)]
            return math.fsum(a[:c+1])/math.fsum(a)
        return math.fsum((1-q)*q**k for k in range(c+1))
    return math.prod(retained(x) for x in nb)


def sweep(folder, hashes):
    # Numeric Mathematica lists. Keys are (N, detuning in MHz).
    summary = checked(folder/'SummaryDeffVsDetAllIons.dat', hashes[0], True)
    table, inputs, factors = {}, {}, {}
    for line in summary.decode('ascii').replace('*^', 'e').splitlines():
        for item in line.split('\t'):
            n, x, freq, center, offset = map(float, item.strip('{}').split(','))
            key = int(n), freq
            if key in table or n != int(n) or offset < 0:
                raise ValueError('Invalid summary row')
            table[key] = (x, center, offset/2)
    for n, digest in enumerate(hashes[1:], 1):
        data = checked(folder/f'exp_dim_N_{n}.dat', digest, True)
        a = np.loadtxt(io.BytesIO(data), skiprows=1)
        nb = a[0, 6:-1].tolist()
        c = int(max(a[:, 0]))
        if len(nb) != n or not (a[:, 6:-1] == nb).all() or not (a[:, 2] == n).all():
            raise ValueError('Unexpected mode data')
        for freq in np.unique(a[:, 4]):
            subset = a[a[:, 4] == freq]
            seq = subset[subset[:, 0].argsort()]
            np.testing.assert_array_equal(seq[:, 0], np.arange(c+1))
            inputs[n, float(freq)] = seq[:, 1].tolist()
        for root in (True, False):
            p, q = (fraction(nb, k, root) for k in (c-1, c))
            factors[n, root] = (q, (1-q)/(2*(q-p)))
    if table.keys() != inputs.keys() or len(table) != 82:
        raise ValueError('Incomplete sweep')
    return table, inputs, factors


def classify(u, v, center, width, f, ordinary):
    """Fit the printed pair and invert each possible linear branch."""
    def hit(shift):
        return max(abs(v+shift-center), abs(abs(shift)/2-width)) <= 1e-6

    def distance(k, sign):
        # C = v + k(v-u), W = sign*k(v-u)/2. k=-1/4 for a flat fit.
        matrix = [[-k, 1+k], [-sign*k/2, sign*k/2]]
        pair = np.linalg.solve(matrix, [center, width])
        return float(np.max(np.abs(pair-[u, v])))

    up = distance(f, 1)
    signed = min(up, distance(f, -1))
    constrained = min(up, distance(-.25, 1))
    diff = v-u
    hits = [hit(f*diff), hit(max(f*diff, -diff/4)), hit(ordinary*diff)]
    return hits, signed, constrained


def population(early, late):
    other, old, factors = early
    table, raw, coeff = late
    if factors != coeff or table.keys() != other.keys():
        raise ValueError('Different July grids or populations')
    hits = {'tied': Counter(), 'unequal': Counter()}
    errors, radii, shared, exceptions = [], [], [], []
    for key, (x, center, width) in table.items():
        n, freq = key
        q, f = coeff[n, True]
        u, v = raw[key][-2:]
        status, rs, rc = classify(u, v, center, width, f, coeff[n, False][1])
        group = hits['tied' if u == v else 'unequal']
        group.update(dict(zip(('signed', 'constrained', 'ordinary'), map(int, status))))
        group['rows'] += 1
        errors.append([abs(x-q), abs(center-2*width-v)])
        radii.append([rs, rc])
        if rc > .0005+1e-10:
            exceptions.append([n, freq, rc])
        same = raw[key][-2:] == old[key][-2:]
        if same != (other[key][2] == width):
            raise ValueError('Check offset changes')
        if len(raw[key]) != len(old[key]):
            raise ValueError('Different cutoffs')
        if same:
            if other[key] != table[key]:
                raise ValueError('Different summaries at shared endpoints')
            pairs = zip(reversed(raw[key]), reversed(old[key]), strict=True)
            shared.append(next((i for i, (a, b) in enumerate(pairs) if a != b), len(raw[key])))
    return dict(direct=hits, compatible_signed_constrained=(
                    np.array(radii) <= .0005+1e-10).sum(axis=0).tolist(),
                incompatible=exceptions, max_fraction_error=max(x for x, _ in errors),
                max_center_minus_twice_width_minus_last=max(x for _, x in errors),
                five_ion_fractions=[coeff[5, root][0] for root in (True, False)],
                shared_pairs=len(shared), common_suffix_range=[min(shared), max(shared)],
                changed_offsets=len(table)-len(shared))


def panel(drawings, frame, ymax, table):
    """Extract colored bar tips only. Outer labeled ticks set both scales."""
    def axis(ticks, coord, end):
        items = drawings[ticks]['items']
        a, b = (items[i][1][coord] for i in (0, -1))
        return lambda u: end*(u-a)/(b-a)
    x, y = axis(frame-2, 0, 50), axis(frame-1, 1, ymax)
    box = drawings[frame]['rect']
    # Colored stems and caps are single line segments. Black averages
    # and polygons are excluded. Colors first occur in increasing N order.
    by_color = defaultdict(list)
    for i, s in enumerate(drawings):
        rgb = s['color']
        if (len(s['items']) == 1 and s['items'][0][0] == 'l'
                and rgb and max(rgb)-min(rgb) > .1 and s['rect'].y0 >= box.y0):
            by_color[rgb].append((i, s['items'][0][-1]))
    rows = []
    if len(by_color) != 5:
        raise ValueError('Expected five sets of colored bars')
    for n, strokes in enumerate(by_color.values(), 1):
        for j in range(0, len(strokes), 8):
            (path, right), (_, left), (_, top), (_, bottom) = strokes[j:j+8:2]
            d, z = (x(right.x)+x(left.x))/2, (y(top.y)+y(bottom.y))/2
            w, sd = (x(right.x)-x(left.x))/2, (y(top.y)-y(bottom.y))/2
            ranked = sorted((abs(c-d), freq) for (ion, freq), (_, c, _) in table.items()
                            if ion == n)
            (error, freq), (second, _) = ranked[:2]
            _, center, width = table[n, freq]
            if not (error < .0003 <= second and abs(w-width) < .0004 and sd > 0):
                raise ValueError(f'Check assignment of drawing {path}')
            rows.append(dict(path=path, N=n, MHz=freq, pdf_D=d, delta=z, delta_sd=sd,
                             archive=center, archive_width=width, next_error=second,
                             width_error=abs(w-width)))
    return rows, x, y


def read_artwork(pdf, late, reference):
    import pymupdf
    table, raw, coeff = late
    with pymupdf.open(stream=checked(pdf, reference['author_pdf']), filetype='pdf') as doc:
        page = doc[4].get_drawings()
        rows, x, y = panel(page, 924, .3, table)
        gaps, _, _ = panel(doc[11].get_drawings(), 747, .6, table)
    curve, = (s for s in page if len(s['items']) == 199)
    points = [curve['items'][0][1]] + [line[-1] for line in curve['items']]
    d, z = np.array([(x(p.x), y(p.y)) for p in points if p in page[924]['rect']]).T
    amp = z*np.sqrt(d)
    guide = dict(vertices=len(d), median=float(np.median(amp)),
                 range=[float(min(amp)), float(max(amp))],
                 max_residual=float(max(abs(z-.370/np.sqrt(d)))))
    # Compare multiplicities. Do not assign individual Fig. 8 measurements
    # within a repeated setting when their identities are unknown.
    counts = Counter((r['N'], r['MHz']) for r in rows)
    keep = Counter((r['N'], r['MHz']) for r in gaps if r['delta'] < .1)
    if len(gaps) != 93 or len(rows) != 58 or keep-counts:
        raise ValueError('Unexpected Fig. 4 / Fig. 8 selection')
    diffs = []
    for r, ref in zip(rows, reference['observations'], strict=True):
        key = r['N'], r['MHz']
        if keep[key] not in (0, counts[key]):
            raise ValueError('Partial setting would require measurement identifiers')
        r['strict'] = bool(keep[key])
        r['thermal'], r['thermal_width'] = r['archive'], r['archive_width']
        if key[0] == 5:
            u, v = raw[key][-2:]
            a = coeff[5, False][1]*(v-u)
            r['thermal'], r['thermal_width'] = v+a, abs(a)/2
        for field in ('path', 'N', 'MHz', 'strict', 'archive', 'archive_width'):
            if r[field] != ref[field]:
                raise ValueError(f'Check {field} at {key}')
        diffs.append([abs(r[k]-ref[k]) for k in
                      ('pdf_D', 'delta', 'delta_sd', 'thermal', 'thermal_width')])
    check = dict(pymupdf=pymupdf.__version__, guide=guide, fig8=len(gaps),
                 symbols=len(rows), settings=len(counts), strict=keep.total(),
                 exceptions=list((counts-keep).elements()),
                 max_D_error=max(abs(r['pdf_D']-r['archive']) for r in rows),
                 min_alternative_error=min(r['next_error'] for r in rows),
                 max_width_error=max(r['width_error'] for r in rows),
                 max_difference_from_PR7=dict(zip(
                     ('pdf_D', 'delta', 'delta_sd', 'thermal', 'thermal_width'),
                     np.max(diffs, axis=0).tolist())))
    return rows, check


def fit(rows, coordinate):
    """Solve log(delta) = intercept(s) - p log(D) by weighted least squares."""
    keys = [(r['N'], r['MHz']) for r in rows]
    counts = Counter(keys)
    equal = np.array([1/counts[k] for k in keys])
    n = np.array([k[0] for k in keys])
    x = np.log([r[coordinate] for r in rows])
    y = np.log([r['delta'] for r in rows])
    groups = np.unique(n)
    design = (n[:, None] == groups).astype(float)

    def slope(a, b, intercepts, weights):
        s = np.sqrt(weights)
        mat = np.column_stack((-a, intercepts))*s[:, None]
        beta, _, rank, _ = np.linalg.lstsq(mat, b*s, rcond=None)
        if rank < mat.shape[1]:
            raise ValueError('Insufficient variation in log D')
        return float(beta[0])

    ones = np.ones(len(rows))
    group_ss = {str(g): float(np.sum((x[n == g]-x[n == g].mean())**2)) for g in groups}
    within = sum(group_ss.values())
    parts = {}
    for g in groups:
        mask = n == g
        unique = len({k for k in counts if k[0] == g})
        parts[str(g)] = dict(symbols=int(mask.sum()), settings=unique,
                             share=group_ss[str(g)]/within,
                             slope=slope(x[mask], y[mask], ones[mask], ones[mask])
                             if unique > 1 else None)
    return dict(symbols=len(rows), settings=len(counts), pooled=slope(x, y, ones, ones),
                within=slope(x, y, design, ones), equal_pooled=slope(x, y, ones, equal),
                equal_within=slope(x, y, design, equal), groups=parts,
                fraction_within=within/float(np.sum((x-x.mean())**2)))


def sensitivity(rows):
    fixed = [r for r in rows if r['archive'] <= 25]
    selected = [r for r in rows if r['thermal'] <= 25]
    high = []
    for r in rows:
        if r['archive'] <= 25:
            continue
        d, w = r['thermal'], r['thermal_width']
        high.append(dict(N=r['N'], MHz=r['MHz'], archive_low=r['archive']-r['archive_width'],
                         D=d, low=d-w, high=d+w, excess=r['delta']-.370/math.sqrt(d),
                         corner=r['delta']-r['delta_sd']-.370/math.sqrt(d-w)))
    return dict(archive=fit(fixed, 'archive'), thermal_fixed=fit(fixed, 'thermal'),
                thermal_resplit=fit(selected, 'thermal'), high=high)


def review(pdf, checkout):
    root = checkout/'legacy'/'clos 2016 prl'
    july = json.loads(checked(RESULTS/'scaling/july.json',
        'd25bdc8cd7a65a4ed5b295a08c4df522b84d07fda42da6d767726e6d673821c4', True))
    reference = json.loads(checked(RESULTS/'scaling/fig4.json',
        '74da3ceda072297ee0d291dba89ee0bde76ffe184e33ab382ff0f5a897ff59a0', True))
    early, late = [sweep(root/f'DP num res_fig_4_2015_07_{day}', july[f'july{day}_sha256_lf'])
                   for day in ('04', '17')]
    rows, artwork = read_artwork(pdf, late, reference)
    result = sensitivity(rows)
    baseline = sensitivity(reference['observations'])
    # Preserve just the coordinates needed to replay the independent fits.
    columns = ['N', 'MHz', 'archive', 'thermal', 'delta']
    return dict(source_revision=july['source_revision'], author_pdf=reference['author_pdf'],
                population=population(early, late), artwork=artwork, regressions=result,
                fit_columns=columns, fit_rows=[[r[k] for k in columns] for r in rows],
                max_extraction_effect=max(abs(result[k][s]-baseline[k][s])
                                         for k in ('archive', 'thermal_fixed', 'thermal_resplit')
                                         for s in ('pooled', 'within', 'equal_pooled', 'equal_within')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    start = time.perf_counter()
    report = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(SCRIPT.read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__)
    report.update(review(args.author_pdf, args.dynamics_checkout))
    report['elapsed_s'] = time.perf_counter()-start
    print(json.dumps(report, indent=2, allow_nan=False))
