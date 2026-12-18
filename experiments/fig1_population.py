# SPDX-License-Identifier: MIT
"""Use Fig. 1(c) as a separate five-ion control for the Fig. 4 convention.

Compare vertical bar positions to two predictions from the same raw sweep.
OpenAI Codex, 2026-12-18, for human review.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
import platform
import time
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fig3_legacy_links import PDF, axis, checked, fitz, summary
from fig4_population import JULY17, PIN, endpoints, factor, fraction, sweep

TABLE = 'a33175ecb5ec7a65bcb8393688605617e225872fc40482c4c067671a547cd942'
RAW = 'f0f1c88b971f55fff5f1d4ef3c3a711ec2d19b525b0bf1a2fcd89310e68ae120'


def check(pdf, src):
    table = list(summary(checked(src/'SummaryDeffVsDet_AllIons_fig1.dat', TABLE)))[4]
    path = src/'DP num res_fig_1_2015_07_30'/'theo_dim_N_5.dat'
    raw = np.loadtxt(checked(path, RAW), skiprows=1)
    # One common occupation column for all modes in the theoretical file.
    if raw.shape != (128, 8) or not np.all(raw[:, [2, 6]] == [5, 1]):
        raise ValueError('Recheck theoretical occupations')
    c, u, v = endpoints(raw, table)
    if not np.all(v > u):
        raise ValueError('Expected increasing pairs in this control')
    exp = sweep(src, 5, JULY17[4])
    with fitz.open(checked(pdf, PDF)) as doc:
        page = doc[1].get_drawings()
    if len(page) != 24247:
        raise ValueError('Recheck drawing indices')
    x = axis(page[307], 0, range(5))
    y = axis(page[308], 1, [0, 20, 40, 60])
    # Fifth group of 15 vertical bars, four objects per symbol.
    top = page[247:307:4]
    bottom = page[249:307:4]
    xy = np.array([b['items'][0][1] for b in top])
    np.testing.assert_allclose(xy, [b['items'][0][1] for b in bottom], rtol=0, atol=.0011)
    center = y(xy[:, 1])
    width = abs(y([b['items'][0][-1].y for b in top])
                - y([b['items'][0][-1].y for b in bottom]))/2
    # Match the entire ordered grid through 2.8 MHz, independent of y.
    np.testing.assert_allclose(table[:, 2], np.arange(16)*.2, rtol=0, atol=1e-12)
    freq = table[:-1, 2]
    x_errors = {str(w): float(max(abs(x(xy[:, 0])*w-freq))) for w in (.7, .71, exp[0, 3])}
    if min(x_errors.values()) > .0001:
        raise ValueError('Recheck the normalized detuning axis')

    def prediction(nb):
        q = nb/(1+nb)
        prev, last = [fraction(q, k, limit=50) for k in (c-1, c)]
        a = factor(prev, last)*(v-u)
        return last, v+a, a/2

    se, ce, we = prediction(exp[0, 6:-1])
    st, ct, wt = prediction(np.ones(5))
    return dict(source_revision=PIN, author_pdf=PDF, pymupdf=fitz.__version__,
                sha256_lf=[TABLE, RAW, JULY17[4]], x_error_MHz=x_errors,
                archived_population=float(table[0, 1]), equal_population=st, fig4_population=se,
                fig4_vs_table_max_abs=float(max(abs(ce-table[:, 3]))),
                equal_vs_pdf_max_abs=float(max(abs(ct[:-1]-center))),
                equal_width_vs_pdf_max_abs=float(max(abs(wt[:-1]-width))),
                table_vs_pdf_max_abs=float(max(abs(table[:-1, 3]-center))),
                columns=['MHz', 'previous', 'last', 'summary', 'summary_width', 'pdf',
                         'pdf_width', 'equal', 'equal_width', 'fig4', 'fig4_width'],
                rows=np.column_stack((freq, u[:-1], v[:-1], table[:-1, 3], table[:-1, 4]/2,
                                      center, width, ct[:-1], wt[:-1], ce[:-1], we[:-1])).tolist())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    start = time.perf_counter()
    result = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__)
    result.update(check(args.author_pdf, args.dynamics_checkout/'legacy'/'clos 2016 prl'))
    result['elapsed_s'] = time.perf_counter()-start
    print(json.dumps(result, indent=2, allow_nan=False))
