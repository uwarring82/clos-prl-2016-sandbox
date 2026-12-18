# SPDX-License-Identifier: MIT
"""Trace the archived sweep endpoints to the author PDF and compare mass conventions.

Pass the same PDF and dynamics checkout as in the Fig. 3 note. All frequencies
are ordinary MHz. The summary diagnostic is exploratory, without attribution
to the historical driver. Prepared by OpenAI Codex, 2026-12-18.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deff_history import JULY17, dimension, sweep
from fig3_legacy_links import PDF, TABLES, axis, checked, fitz, markers, summary
from fig4_selection import INDEX, starts, unique


def endpoints(raw, table):
    nc = int(max(raw[:, 0]))
    def column(c):
        block = raw[raw[:, 0] == c]
        block = block[np.argsort(block[:, 4])]
        np.testing.assert_allclose(block[:, 4], table[:, 2], atol=1e-10, rtol=0)
        return block[:, 1]
    end, before = column(nc), column(nc-1)
    central, offset = table[:, 3:5].T
    residual = central-offset-end
    np.testing.assert_allclose(residual, 0, atol=1e-12, rtol=0)
    np.testing.assert_allclose(table[:, 1], table[0, 1], atol=1e-12, rtol=0)
    nb = raw[0, 6:-1]
    q = nb/(1+nb)
    def mass(c, power):
        return np.prod(1-q**((c+1)*power))
    # Two distinct tests: ordinary thermal population and the numerical
    # pattern suggested by the archived field. The latter is descriptive.
    reported = table[0, 1]
    half = mass(nc, .5)
    scale = reported/half
    half_prev = scale*mass(nc-1, .5)
    # Condition on the reported last abscissa, extrapolate its previous
    # abscissa using only the ratio of the two half-exponent products.
    inferred = end+.5*(end-before)*(1-reported)/(reported-half_prev)
    usual = mass(nc, 1)
    control = end+.5*(end-before)*(1-usual)/(usual-mass(nc-1, 1))
    return dict(nc=nc, distinct_detunings=len(end), summary_col2=float(reported),
                thermal_mass=float(usual), half_exponent_product=float(half),
                max_center_minus_offset_minus_final_abs=float(max(abs(residual))),
                max_shift=float(max(abs(central-end))),
                conditional_hits_1e_6=int(sum(abs(inferred-central) < 1e-6)),
                conditional_max_error=float(max(abs(inferred-central))),
                thermal_control_max_error=float(max(abs(control-central))))


def bars(page, start, count, ticks, table):
    # Compare both horizontal endpoints to half of column five. The match
    # to column four is a consistency check, not an independent assignment.
    x = axis(page[ticks], 0, np.arange(6)*10)
    centers = x(starts(page, start, count, 8)[0])
    right = x(starts(page, start, count, 8, 2)[0])
    left = x(starts(page, start+2, count, 8, 2)[0])
    ids = unique(abs(centers[:, None]-table[:, 3]) < .0003)
    half = table[ids, 4]/2
    error = np.maximum(abs(right-centers-half), abs(centers-left-half))
    np.testing.assert_allclose(error, 0, atol=.0004, rtol=0)
    return dict(count=count, max_center_error=float(max(abs(centers-table[ids, 3]))),
                max_one_sided_width_error=float(max(error)))


def one_ion(fig3, fig4, table):
    # Match the 13 symbols using fluctuations alone, independent of D_eff.
    x3, _ = markers(fig3[95:116])
    _, y3 = markers(fig3[642:663])
    det = axis(fig3[92], 0, range(5))(x3)*.724
    delta = axis(fig3[640], 1, [0, .1, .2, .3])(y3)
    x4, y4 = markers(fig4[440:453])
    deff = axis(fig4[922], 0, np.arange(6)*10)(x4)
    fluct = axis(fig4[923], 1, [0, .1, .2, .3])(y4)
    i = unique(abs(fluct[:, None]-delta) < .00025)
    j = unique(abs(det[i, None]-table[:, 2]) < .0001)
    freq = table[j, 2]
    p4 = dimension(20, freq)
    exact = dimension(20, freq, order=None)
    diff = deff-table[j, 3]
    np.testing.assert_allclose(diff, 0, atol=.0001, rtol=0)
    return dict(count=len(i), distinct_detunings=len(np.unique(freq)),
                max_abs=float(max(abs(diff))), rms=float(np.sqrt(np.mean(diff**2))),
                max_operator_shift=float(max(abs(p4-exact))),
                largest_change_MHz=float(freq[np.argmax(abs(p4-exact))]),
                columns=['detuning_MHz', 'delta', 'D_author', 'summary', 'raw_P4', 'raw_exp'],
                rows=np.column_stack((freq, fluct, deff, table[j, 3], p4, exact)).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    src = args.dynamics_checkout / 'legacy' / 'clos 2016 prl'
    name = 'SummaryDeffVsDet_AllIons_fig4.dat'
    checked(src / 'DP num res_fig_4_2015_07_17' / 'SummaryDeffVsDetAllIons.dat', TABLES[name])
    tables = list(summary(checked(src / name, TABLES[name])))
    with fitz.open(checked(args.author_pdf, PDF)) as doc:
        e, f, h = [doc[i].get_drawings() for i in [3, 4, 11]]
    rows = []
    for n, (table, idx, digest) in enumerate(zip(tables, INDEX, JULY17, strict=True), 1):
        b, t, n4, n8 = idx[-4:]
        rows.append(dict(N=n, sweep=endpoints(sweep(src, n, digest), table),
                         fig4=bars(f, b, n4, 922, table), fig8=bars(h, t, n8, 745, table)))
    print(json.dumps(dict(author_pdf=PDF, pymupdf=fitz.__version__, all_ions=rows,
                          one_ion=one_ion(e, f, tables[0])), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
