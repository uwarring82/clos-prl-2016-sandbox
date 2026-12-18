# SPDX-License-Identifier: MIT
"""Replot the selected Figure 4(b) symbols and the five-ion sensitivity analysis.

New diagnostic figure, prepared by OpenAI Codex for human review, 2026-12-18.
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def plot(output):
    record = json.loads((ROOT/'results/scaling/fig4.json').read_text())
    fields = ['N', 'MHz', 'archive', 'thermal', 'delta']
    n, mhz, d, thermal, y = np.array([[r[k] for k in fields] for r in record['observations']]).T
    five = n == 5
    widths = np.array([r['archive_width'] for r in record['observations']])
    cross = (d > 25) & (thermal <= 25)
    np.testing.assert_array_equal(cross, abs(d-25) < widths)
    # Two distinct detunings have exactly the same recovered ordinate.
    tied = five & np.isin(mhz, [.6, 1.4])
    if sum(tied) != 2 or np.ptp(y[tied]) > 1e-8:
        raise ValueError('Recheck coincident ordinates')
    np.testing.assert_allclose(sorted(mhz[cross]), [.2, 1.6], atol=1e-8, rtol=0)
    if (len(n), sum(five), sum(d > 25), sum((d > 25) & ~five)) != (58, 11, 7, 0):
        raise ValueError('Recheck the selection and panel labels')
    low = d <= 25
    slope = np.polyfit(np.log(d[low]), np.log(y[low]), 1)[0]
    teal, rust, navy, gray = '#006F80', '#AD491A', '#152F44', '#51677A'
    plt.rcParams.update({'font.size': 11, 'text.color': navy, 'axes.labelcolor': navy,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#a7b9c3'})
    fig = plt.figure(figsize=(12, 6.7))
    a = fig.add_axes([.078, .22, .39, .505])
    b = fig.add_axes([.579, .22, .394, .505])
    fig.text(.028, .925, 'Only the five-ion series extends beyond an effective dimension of 25',
             fontsize=16.5, weight='bold')
    symbols = [Line2D([], [], marker='o', ls='', mec='white', mfc='#7B93AA', ms=7, label='1–4 ions'),
               Line2D([], [], marker='o', ls='', mec='white', mfc=teal, ms=8, label='5 ions, archive'),
               Line2D([], [], marker='s', ls='', mec=rust, mew=1.5, mfc='white', ms=6,
                      label='5 ions, thermal secant'),
               Line2D([], [], lw=1.6, color=navy, label=r'Author guide  $0.370/\sqrt{D_{\mathrm{eff}}}$')]
    fig.legend(handles=symbols, loc='center left', bbox_to_anchor=(.013, .863), frameon=False,
               ncol=4, handlelength=2, handletextpad=.5, columnspacing=2, fontsize=11)
    fig.text(.028, .79, 'A    Pooled trend in Figure 4(b)', weight='bold', fontsize=13.5)
    fig.text(.028, .746, f'Log–log slope below 25     {slope:.3f}   •   Guide     −0.500'.replace('-', '−'),
             color=gray)
    fig.text(.524, .79, 'B    Five-ion coordinates', weight='bold', fontsize=13.5)
    fig.text(.524, .746, 'Two detunings cross 25 when the weights change.', color=gray)
    for ax in (a, b):
        ax.grid(axis='y', color='#dbe4e9', linewidth=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, pad=5)
        ax.set_xlabel(r'Effective dimension  $D_{\mathrm{eff}}$', labelpad=8)
        ax.set_ylabel(r'Spin fluctuation  $\delta_{\mathrm{exp}}$', labelpad=8)
        ax.axvline(25, color='#658398', lw=1.1, ls=(0, (3, 3)), zorder=1)
    a.set(xscale='log', yscale='log', xlim=(1.8, 52), ylim=(.042, .312))
    a.set_xticks([2, 3, 5, 10, 15, 25, 50], ['2', '3', '5', '10', '15', '25', '50'])
    yticks = [.05, .075, .1, .15, .2, .3]
    a.set_yticks(yticks, [f'{v:.3f}' if v == .075 else f'{v:.2f}' for v in yticks])
    a.minorticks_off()
    x = np.geomspace(1.8, 52, 200)
    a.plot(x, .370/np.sqrt(x), color=navy, lw=1.6, zorder=1)
    a.scatter(d[~five], y[~five], s=29, fc='#7B93AA', ec='white', lw=.6)
    a.scatter(d[five], y[five], s=44, fc=teal, ec='white', lw=.8)
    a.text(22.5, .262, '51 symbols', ha='right', color=gray, fontsize=10)
    a.text(27.5, .262, '7 symbols', color=teal, fontsize=10, weight='bold')
    b.set(xlim=(10, 46), ylim=(.074, .123), xticks=[10, 15, 20, 25, 30, 35, 40, 45],
          yticks=np.arange(8, 13)/100)
    for i in np.flatnonzero(five):
        b.hlines(y[i], thermal[i], d[i], lw=2.2 if cross[i] else 1.5,
                 color=navy if cross[i] else '#8DA7B6', zorder=2)
        # The thermal square at 0.60 MHz surrounds the archived dot
        # at 1.40 MHz without moving either center.
        size = 96 if mhz[i] == .6 else (12 if mhz[i] in [.3, 1.4] else 24)
        b.scatter(d[i], y[i], s=32 if mhz[i] in [.3, 1.4] else 41, fc=teal, ec='white',
                  lw=.7, zorder=4)
        b.scatter(thermal[i], y[i], s=size, marker='s', fc='white', ec=rust, lw=1.2, zorder=3)
        if cross[i]:
            b.annotate(f'{mhz[i]:.2f} MHz', xy=(d[i], y[i]), xytext=(10, 0),
                       textcoords='offset points', ha='left', va='center', color=navy,
                       weight='bold', fontsize=10.5)
    fig.text(.028, .079, 'Each dot represents one symbol. The two labeled symbols have archived '
             'horizontal bars spanning 25. Uncertainty bars omitted.', fontsize=10.15)
    fig.text(.028, .035, 'At δ ≈ 0.097 the 0.60 MHz square surrounds the 1.40 MHz dot.'
             '   •   Clos et al. (2016), arXiv:1509.07712v2.', color=gray, fontsize=10.1)
    fig.savefig(output, dpi=180, format='png', facecolor='white')
    plt.close(fig)
    subprocess.run([sys.executable, '-I', ROOT/'tools/strip_png_text.py', output], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix.lower() != '.png':
        parser.error('Choose an unused .png path')
    plot(args.output)
