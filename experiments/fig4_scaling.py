# SPDX-License-Identifier: MIT
"""Fixed-guide Fig. 4(b) sensitivity to the population coordinate, Clos et al.

Use AUTHOR_PDF for extraction, or omit it to replay the statistics from
the stored marker coordinates. OpenAI Codex, 2026-12-18, for human review.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent))
from deff_history import checked

POPULATION = '82f4ff240383f2ef943bd00b548428549b10e91e24661fbdbd0f23a6c52ef65a'
SELECTION = '8dd8a9d3bb72eb785d6b768ebdf903608fe9fec505976cca1e6a57dcaba9371f'
GUIDE = .370
CUT = 25.


def guide(page, x, y):
    """Use only the original line knots lying inside the visible axes."""
    segments = page[874]['items']
    if (len(segments) != 199 or any(p[0] != 'l' for p in segments)
            or any(a[2] != b[1] for a, b in zip(segments, segments[1:]))):
        raise ValueError('Recheck guide path')
    u, v = np.array([segments[0][1]]+[p[2] for p in segments]).T
    box = page[924]['rect']
    inside = (u >= box.x0) & (u <= box.x1) & (v >= box.y0) & (v <= box.y1)
    d, z = x(u[inside]), y(v[inside])
    a = z*np.sqrt(d)
    if len(d) != 101 or abs(a-GUIDE).max() > .0003:
        raise ValueError('Unexpected guide normalization or range')
    return dict(knots=len(d), d_range=[float(d.min()), float(d.max())],
                median=float(np.median(a)), amplitude_range=[float(a.min()), float(a.max())],
                max_vertical_error=float(max(abs(z-GUIDE/np.sqrt(d)))))


def inputs():
    pop = checked(ROOT/'results/population/fig4.json', POPULATION)
    sel = checked(ROOT/'results/fig3/selection.json', SELECTION)
    return json.loads(pop.read_text())['series'], json.loads(sel.read_text())


def extract(pdf):
    from fig4_selection import INDEX, PDF, axis, checked as checked_pdf, fitz, starts, unique
    groups, selection = inputs()
    with fitz.open(checked_pdf(pdf, PDF)) as doc:
        page = doc[4].get_drawings()
    if len(page) != 933:
        raise ValueError('Unexpected author page')
    x = axis(page[922], 0, np.arange(6)*10)
    y = axis(page[923], 1, [0, .1, .2, .3])
    y_a = axis(page[334], 1, [0, .1, .2, .3])
    rows = []
    for s, mask, idx in zip(groups, selection, INDEX, strict=True):
        n = s['N']
        a, b, _, count, _ = idx[-5:]
        raw = np.array(s['rows'])
        u, v = starts(page, b, count, 8)
        d, z = x(u), y(v)
        match = unique(abs(d[:, None]-raw[:, 3]) < .0003)
        np.testing.assert_allclose(z, y_a(starts(page, a, count, 4)[1]), atol=1e-5, rtol=0)
        right = x(starts(page, b, count, 8, 2)[0])
        left = x(starts(page, b+2, count, 8, 2)[0])
        for distances in [right-d, d-left]:
            np.testing.assert_allclose(distances, raw[match, 4], atol=.0004, rtol=0)
        top = y(starts(page, b+4, count, 8, 2)[1])
        bottom = y(starts(page, b+6, count, 8, 2)[1])
        np.testing.assert_allclose((top+bottom)/2, z, atol=4e-6, rtol=0)
        excluded = {e['MHz'] for e in mask['strict_exceptions'] if e['included']}
        for j, k in enumerate(match):
            mhz, prev, last, archive, width = raw[k, :5]
            shift = s['ordinary_factor']*(last-prev)
            root_shift = s['factor']*(last-prev)
            # Change only N=5 for the main comparison. All its steps rise
            # and the signed secant reconstructs all its archived centers.
            if n == 5 and (last <= prev or abs(last+root_shift-archive) > 1e-6):
                raise ValueError('Five-ion secant control failed')
            rows.append(dict(N=n, MHz=mhz, path=b+8*j, strict=mhz not in excluded,
                             delta=z[j], delta_sd=(top[j]-bottom[j])/2, pdf_D=d[j],
                             archive=archive, archive_width=width,
                             thermal=last+shift if n == 5 else archive,
                             thermal_width=abs(shift)/2 if n == 5 else width,
                             all_thermal=last+shift, all_root=last+root_shift, last=last))
    return dict(author_pdf=PDF, pymupdf=fitz.__version__, population_sha256_lf=POPULATION,
                selection_sha256_lf=SELECTION, guide=guide(page, x, y), observations=rows)


def exponent(d, z, groups=None, weights=None):
    """Descriptive log-log slope with one intercept or separate intercepts by N."""
    x, y = np.log(d), np.log(z)
    if groups is None:
        groups = np.zeros(len(x))
    if weights is None:
        weights = np.ones(len(x))
    for group in np.unique(groups):
        k = groups == group
        x[k] -= np.average(x[k], weights=weights[k])
        y[k] -= np.average(y[k], weights=weights[k])
    return float(-np.dot(weights*x, y)/np.dot(weights*x, x))


def analyze(rows):
    def col(name):
        return np.array([r[name] for r in rows])
    n, mhz, z, sd = map(col, ['N', 'MHz', 'delta', 'delta_sd'])
    original = col('archive')
    fixed = original <= CUT
    strict = col('strict')
    settings = np.column_stack((n, mhz))
    if len(rows) != 58 or int(sum(strict)) != 56 or min(z-sd) <= 0 or min(sd) <= 0:
        raise ValueError('Recheck sample and vertical bars')

    def lower(d, keep):
        x, y, ions = d[keep], z[keep], n[keep]
        keys, inv, counts = np.unique(settings[keep], axis=0, return_inverse=True,
                                      return_counts=True)
        # Partition centered sums of squares by ion count. This quantifies
        # how much log-D variation is left for the within-N slope.
        logs = np.log(x)
        masks = [ions == i for i in np.unique(ions)]
        within = [np.sum((logs[k]-logs[k].mean())**2) for k in masks]
        fraction = float(sum(within)/np.sum((logs-logs.mean())**2))
        # Repeat group means by their observed multiplicity in log space.
        means = np.array([[logs[k].mean(), np.log(y[k]).mean()] for k in masks])
        between = exponent(*np.exp(means.T), weights=np.array([k.sum() for k in masks]))
        return dict(symbols=len(x), settings=len(keys), exponent=exponent(x, y),
                    within_N_logD_variance_fraction=fraction, between_N_exponent=between,
                    guide_rms=float(np.mean((y-GUIDE/np.sqrt(x))**2)**.5),
                    equal_setting_exponent=exponent(x, y, weights=1/counts[inv.ravel()]),
                    within_N_exponent=exponent(x, y, groups=ions),
                    strict_exponent=exponent(d[keep & strict], z[keep & strict]),
                    omit_N={str(i): exponent(x[ions != i], y[ions != i])
                            for i in np.unique(ions)})

    def upper(d, width, keep):
        x, y = d[keep], z[keep]
        diff = y-GUIDE/np.sqrt(x)
        worst = y-sd[keep]-GUIDE/np.sqrt(x-width[keep])
        return dict(symbols=len(x), ions=np.unique(n[keep]).tolist(),
                    mean_excess=float(diff.mean()), above=int(sum(diff > 0)),
                    median_ratio=float(np.median(y*np.sqrt(x)/GUIDE)),
                    lower_corner_above=int(sum(worst > 0)), min_corner_excess=float(min(worst)))

    out = dict(guide_amplitude=GUIDE, boundary=CUT, settings=len(np.unique(settings, axis=0)))
    for key in ['archive', 'thermal']:
        d, w = col(key), col(key+'_width')
        keep = d <= CUT
        if np.any(d <= w) or np.any(w < 0):
            raise ValueError('Invalid horizontal interval')
        out[key] = dict(fixed_low=lower(d, fixed), own_low=lower(d, keep),
                        fixed_high=upper(d, w, ~fixed), own_high=upper(d, w, ~keep),
                        span_cut_paths=col('path')[(d-w <= CUT) & (CUT < d+w)].tolist(),
                        above_with_full_bar=int(sum(d-w > CUT)),
                        fixed_low_at_bar_ends=[exponent(i[fixed], z[fixed]) for i in (d-w, d+w)])
    out['crossing_paths'] = col('path')[(col('thermal') <= CUT) != fixed].tolist()
    out['controls'] = {key: dict(fixed_low_exponent=exponent(col(key)[fixed], z[fixed]),
                                 above_cut=int(sum(col(key) > CUT)))
                       for key in ['all_root', 'all_thermal', 'last']}
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path, nargs='?')
    args = parser.parse_args()
    if args.author_pdf:
        clock = time.perf_counter()
        report = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                      script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                      python=platform.python_version(), numpy=np.__version__)
        report.update(extract(args.author_pdf))
        report['statistics'] = analyze(report['observations'])
        report['elapsed_s'] = time.perf_counter()-clock
    else:
        stored = json.loads((ROOT/'results/scaling/fig4.json').read_text())
        report = analyze(stored['observations'])
    print(json.dumps(report, indent=2, allow_nan=False))
