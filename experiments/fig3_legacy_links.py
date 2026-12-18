# SPDX-License-Identifier: MIT
"""Cross-check Fig. 3(a) dashed curves and Fig. 4(b) one-ion points.

Run with AUTHOR_PDF and a checkout of uwarring82/iontrap-dynamics at
b7f1d7bea783d98119781ff2966b3939f9958346. Read only the pinned numerical
tables, without importing external code. Use the same author PDF and
PyMuPDF version as clos_figure_check.py. No interpolation or fitting
of any model parameters. Prepared with OpenAI Codex.
"""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import pymupdf as fitz

sys.path.insert(0, str(Path(__file__).resolve().parent))
from clos_figure_check import PDF, anchors, axis, checked, markers, rms, thermal_ed

# SHA-256 after CRLF-to-LF normalization, in order of use.
TABLES = {
    'SummaryETHVsDet_AllIons_fi3and4.dat':
        '596e1926a4a8fdb996e90d3b83a6769beef171368657027bc01a87a9dbd86209',
    'SummaryDeffVsDet_AllIons_fig4.dat':
        '28026e97cff0bf01eee403ee05dfe36aac78d029c5890944f236c99bb42afcd4',
    'DP num res_fig_4_2015_07_17/exp_dim_N_1.dat':
        '2beb99c401a6d63e77003be6c8fb3694cf8e7b0c72eba51857ff9948c318b417',
}


JULY = 'DP num res_ETH_fig_3_2015_07_30'
SWEEPS = [
    'cf54bca67159466a82a4dfb11b73031ace380d95142ab0429e5155c2c458eeed',
    'da0eda9bf1b4a216fc75128fcbdb23b2f28a20cd65373d05166da6c101080e97',
    '1c6b1bcaf8944d9e6c773ef93f16d253b181a8cf5312919ad46d284e5547e198',
    '8289d17e54198495ec605faaa23e997f8c0fdb2a12b2bbfcffb82c0b5bde9d73',
    'b08f1b6d96ace308b848503e2d5c93c2bc20c3ce0c15b7948afae671977b338a',
]


def check_sweep(src, table):
    """The final raw value equals the summary center minus its half-width."""
    n = int(table[0, 0])
    c = [20, 20, 16, 8, 5][n-1]
    path = checked(src / JULY / f'exp_ETH_N_{n}.dat', SWEEPS[n-1])
    raw = np.loadtxt(path, skiprows=1)
    if len(raw) != len(table)*(c+1) or not np.all(raw[:, 4] == n):
        raise ValueError(f'Unexpected sweep for N={n}')
    for k in range(c+1):
        block = raw[raw[:, 0] == k]
        end = block[np.argsort(block[:, 6])]
        np.testing.assert_allclose(end[:, 6], table[:, 2], atol=1e-10, rtol=0)
    # Check all settings before reporting the common values.
    settings = np.column_stack((raw[:, 5], raw[:, 7:-1]))
    if not np.all(settings == settings[0]):
        raise ValueError(f'Nonuniform parameters for N={n}')
    diff = table[:, 3]-table[:, 4]-end[:, 1]
    np.testing.assert_allclose(diff, 0, atol=1e-12, rtol=0)
    return dict(cutoff=c, rows=len(raw), axial_MHz=float(settings[0, 0]),
                drive_MHz=float(settings[0, 1]), nbar=settings[0, 2:].tolist(),
                max_abs_summary_minus_width_minus_last=float(max(abs(diff))),
                max_width=float(max(table[:, 4])))


def summary(path):
    # Tab-separated Mathematica lists per N. Only numeric conversion.
    for n, line in enumerate(path.read_text(encoding="ascii").splitlines(), 1):
        a = np.array([[float(x.replace('*^', 'e')) for x in cell.strip('{}').split(',')]
                      for cell in line.split('\t')])
        if a.shape[1] != 5 or not np.all(a[:, 0] == n):
            raise ValueError(f'Unexpected summary row {n}')
        yield a[np.argsort(a[:, 2])]  # N=3 is not in frequency order.


def check(pdf, root):
    src = root / 'legacy' / 'clos 2016 prl'
    eth, dim, sweep = [checked(src / name, h) for name, h in TABLES.items()]
    with fitz.open(checked(pdf, PDF)) as doc:
        e, f = doc[3].get_drawings(), doc[4].get_drawings()
    # Drawing indices of dashed red path, x ticks, and Table III axial MHz.
    panels = [(87, 92, .724), (119, 249, .707), (286, 341, .707),
              (359, 431, .708), (526, 534, .709)]
    dashed = []
    checked(src / JULY / eth.name, TABLES[eth.name])
    means = list(summary(eth))
    for table, (j, k, w) in zip(means, panels, strict=True):
        px, py = anchors(e[j])
        det = axis(e[k], 0, range(5))(px) * w
        mu = axis(e[k+1], 1, [-.3, 0, .3, .6])(py)
        np.testing.assert_allclose(det, table[:, 2], atol=1e-4, rtol=0)
        np.testing.assert_allclose(mu, table[:, 3], atol=1e-4, rtol=0)
        dashed.append(dict(N=int(table[0, 0]), knots=len(det), sweep=check_sweep(src, table),
                           inside=int(((det <= 4*w) & (mu >= -.4) & (mu <= .7)).sum()),
                           max_MHz=float(max(abs(det-table[:, 2]))),
                           rms_mu=rms(mu-table[:, 3]),
                           max_mu=float(max(abs(mu-table[:, 3])))))

    # Read all N=1 Fig. 3 marker centers in drawing order, including three
    # zero-detuning series. The archived tables have only one row per frequency.
    dx, my = markers(e[95:116])
    sx, sy = markers(e[642:663])
    np.testing.assert_allclose(dx, sx, atol=.001, rtol=0)
    freq = axis(e[92], 0, range(5))(dx) * .724
    obs = axis(e[93], 1, [-.3, 0, .3, .6])(my)
    sd = axis(e[640], 1, [0, .1, .2, .3])(sy)

    def match(a):
        hits = abs(freq[:, None]-a[:, 2]) < 1e-4
        if not np.all(hits.sum(axis=1) == 1):
            raise ValueError("Nonunique or missing frequency")
        return a[hits.argmax(axis=1), 3]

    gap = abs(obs-match(means[0]))
    keep = gap < .1
    deff = next(summary(dim))
    # Compare with the last cutoff in each July 17 sweep, rounded to 0.001.
    rows = np.loadtxt(sweep, skiprows=1)
    end = rows[rows[:, 0] == 20]
    np.testing.assert_allclose(end[:, 4], deff[:, 2], rtol=0, atol=1e-9)
    np.testing.assert_allclose(end[:, 1], deff[:, 3], rtol=0, atol=.0005)
    # Same Eq. (5) code as the earlier comparison, with the archived
    # drive, axial frequency and occupation from the July 17 sweep.
    np.testing.assert_allclose(end[:, [2, 3, 5, 6]], np.tile([1, .724, .73, .8], (len(end), 1)),
                               atol=1e-10, rtol=0)
    eq5 = np.array([thermal_ed(np.array([0.]), 20, r[5], r[4], r[6], r[3])[1] for r in end])
    x4, y4 = markers(f[440:453])
    d4 = axis(f[922], 0, np.arange(6)*10)(x4)
    s4 = axis(f[923], 1, [0, .1, .2, .3])(y4)
    d3 = match(deff)[keep]
    np.testing.assert_allclose(d4, d3, atol=1e-4, rtol=0)
    np.testing.assert_allclose(s4, sd[keep], atol=1e-5, rtol=0)
    return dict(dashed_fig3a=dashed, fig4b_N1=dict(
        measured=len(freq), selected=len(s4), selected_MHz=freq[keep].round(3).tolist(),
        closest_gap_to_threshold=float(min(abs(gap-.1))),
        max_deff=float(max(abs(d4-d3))), max_sd=float(max(abs(s4-sd[keep]))),
        sweep_nc20_rows=len(end), sweep_zero_deff=float(end[0, 1]),
        eq5_finite_zero_deff=float(eq5[0]),
        max_abs_eq5_finite_minus_sweep=float(max(abs(eq5-end[:, 1])))))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('author_pdf', type=Path)
    parser.add_argument('dynamics_checkout', type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.author_pdf, args.dynamics_checkout), indent=2, allow_nan=False))
