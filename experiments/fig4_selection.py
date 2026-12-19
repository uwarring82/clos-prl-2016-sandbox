# SPDX-License-Identifier: MIT
"""Audit the postselection linking arXiv v2 Figs. 3, 4 and 8.

Run with AUTHOR_PDF and DYNAMICS_CHECKOUT as for fig3_legacy_links.py.
Requires both companion scripts. Compare curve/table central values with
artwork. Testing a selection rule is not evidence that it was used.
Prepared with OpenAI Codex.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pymupdf as fitz

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig3_legacy_links import PDF, TABLES, axis, checked, markers, summary

# Drawing indices for each N, zero-based. For Fig. 3, x ticks in (a), y
# ticks in (b), axial MHz, first marker in (a), number. For Figs. 4(a),
# 4(b) and 8, first error-bar group in each, then counts in 4 and 8.
INDEX = [
    (92, 640, .724, 95, 21, 0, 336, 0, 13, 21),
    (249, 789, .707, 252, 31, 65, 453, 168, 18, 28),
    (341, 872, .707, 344, 12, 155, 615, 392, 5, 11),
    (431, 952, .708, 434, 16, 185, 665, 480, 11, 16),
    (534, 1040, .709, 537, 17, 240, 764, 608, 11, 17),
]


def unique(hits):
    if not np.all(hits.sum(axis=1) == 1):
        raise ValueError("Missing or ambiguous match")
    return hits.argmax(axis=1)


def starts(page, start, n, stride, endpoint=1):
    # Error-bar stems begin at the data centers, independent of symbol shape.
    return np.array([obj['items'][0][endpoint] for obj in
                     page[start:start+n*stride:stride]]).T


def check(pdf, root):
    src = root / 'legacy' / 'clos 2016 prl'
    eth, dim = [summary(checked(src / name, h)) for name, h in list(TABLES.items())[:2]]
    with fitz.open(checked(pdf, PDF)) as doc:
        e, f, h = [doc[i].get_drawings() for i in [3, 4, 11]]
    g = axis(h[746], 1, [0, .2, .4, .6])
    np.testing.assert_allclose(g(h[744]['rect'].y0), .1, atol=1e-5, rtol=0)
    out = []
    for mean, d, idx in zip(eth, dim, INDEX, strict=True):
        k, r, w, j, n, a, b, t, n4, n8 = idx
        x, y = markers(e[j:j+n])
        u, v = markers(e[r+2:r+2+n])
        freq = axis(e[k], 0, range(5))(x)*w
        np.testing.assert_allclose(axis(e[r-1], 0, range(5))(u)*w, freq,
                                   atol=1e-4, rtol=0)
        obs = axis(e[k+1], 1, [-.3, 0, .3, .6])(y)
        sd = axis(e[r], 1, [0, .1, .2, .3])(v)
        gap = abs(obs-mean[unique(abs(freq[:, None]-mean[:, 2]) < 1e-4), 3])
        deff = d[unique(abs(freq[:, None]-d[:, 2]) < 1e-4), 3]

        x4, y4 = starts(f, b, n4, 8)
        d4 = axis(f[922], 0, np.arange(6)*10)(x4)
        s4 = axis(f[923], 1, [0, .1, .2, .3])(y4)
        s4a = axis(f[334], 1, [0, .1, .2, .3])(starts(f, a, n4, 4)[1])
        np.testing.assert_allclose(s4, s4a, atol=1e-5, rtol=0)
        i4 = unique((abs(d4[:, None]-deff) < 3e-4) & (abs(s4[:, None]-sd) < 1e-5))
        x8, y8 = starts(h, t, n8, 8)
        d8 = axis(h[745], 0, np.arange(6)*10)(x8)
        g8 = g(y8)
        low8 = g(starts(h, t+6, n8, 8, endpoint=2)[1])
        i8 = unique((abs(d8[:, None]-deff) < 3e-4) & (abs(g8[:, None]-gap) < 1e-4))
        if not (np.all(np.diff(i4) > 0) and np.all(np.diff(i8) > 0)):
            raise ValueError("Point order mismatch")
        keep = gap < .1
        # Both tests are evaluated against the observed selection, i4.
        np.testing.assert_array_equal(np.flatnonzero(keep), i8[g8 < .1])
        # Flag every disagreement, even one missing from the Fig. 8 range.
        if not np.all(np.isin(i4, i8)):
            raise ValueError("Selected point missing from Fig. 8")
        mismatch = np.flatnonzero((g8 < .1) != np.isin(i8, i4))
        out.append(dict(
            N=int(d[0, 0]), fig3=n, fig8=n8, fig4=n4, strict=int(keep.sum()),
            absent_fig8_gaps=gap[~np.isin(np.arange(n), i8)].round(5).tolist(),
            max_deff_4=float(max(abs(d4-deff[i4]))), max_sd_4=float(max(abs(s4-sd[i4]))),
            max_deff_8=float(max(abs(d8-deff[i8]))), max_gap_8=float(max(abs(g8-gap[i8]))),
            strict_exceptions=[dict(MHz=round(float(freq[i8[p]]), 3),
                                    gap8=float(g8[p]), error8=float(g8[p]-low8[p]),
                                    included=bool(i8[p] in i4)) for p in mismatch],
            lower_endpoint_under_point_one_matches=bool(np.array_equal(i8[low8 < .1], i4)),
            center_under_point_eleven_matches=bool(np.array_equal(np.flatnonzero(gap < .11), i4)),
            max_included_gap=float(max(gap[i4])),
            min_excluded_gap=float(min(gap[~np.isin(np.arange(n), i4)]))))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.author_pdf, args.dynamics_checkout), indent=2, allow_nan=False))
