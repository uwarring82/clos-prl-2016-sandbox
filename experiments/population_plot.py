# SPDX-License-Identifier: MIT
"""Illustrate the five-ion population checks from the stored result files.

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
import numpy as np
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results/population'


def plot(output):
    six = json.loads((RESULTS/'fig6.json').read_text())
    _, cutoff, observed, _, half, ordinary = np.array([r for r in six['rows'] if r[0] == 5]).T
    four = json.loads((RESULTS/'fig4.json').read_text())
    group, = (r for r in four['series'] if r['N'] == 5)
    row, = (r for r in group['rows'] if r[0] == 0)
    d, archived, width = row[1:3], row[3], row[4]
    xs = [[group['previous'], group['last']],
          [group['ordinary_previous'], group['ordinary_last']]]
    blue, rust, navy, gray = '#006F80', '#AD491A', '#152F44', '#51677A'
    plt.rcParams.update({'font.size': 11, 'text.color': navy, 'axes.labelcolor': navy,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#a7b9c3'})
    fig = plt.figure(figsize=(12, 6.2))
    a = fig.add_axes([.075, .231, .333, .48])
    b = fig.add_axes([.505, .231, .284, .48])
    c = fig.add_axes([.802, .231, .173, .48], sharey=b)
    fig.text(.028, .925, 'How the population convention shifts the five-ion estimate',
             fontsize=19, weight='bold')
    handles = [Line2D([], [], lw=2.4, color=blue, label='Normalized square-root weights'),
               Line2D([], [], lw=2.4, color=rust, label='Thermal probabilities'),
               Line2D([], [], marker='o', ls='', mec=navy, mew=1.5, mfc='white', ms=7,
                      label='Author artwork or archived summary')]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(.018, .867),
               frameon=False, ncol=3, handlelength=2.3, columnspacing=2.3, fontsize=11)
    fig.text(.028, .778, 'A    Figure 6 coordinates', weight='bold', fontsize=13.5)
    fig.text(.028, .735, 'All five modes have mean occupation 1.', color=gray)
    fig.text(.453, .778, 'B    Figure 4 at zero detuning', weight='bold', fontsize=13.5)
    fig.text(.453, .735, 'Mean occupations   ' + ',  '.join(f'{v:g}' for v in group['nbar']), color=gray)
    for ax in (a, b, c):
        ax.grid(axis='y', color='#dbe4e9', linewidth=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, pad=5)
    a.set(xlim=(.65, 7.35), ylim=(0, 1.04), xticks=cutoff, yticks=np.arange(6)/5)
    a.plot(cutoff, ordinary, color=rust, lw=2.4, marker='.', ms=7)
    a.plot(cutoff, half, color=blue, lw=2.4)
    a.scatter(cutoff, observed, facecolor='white', edgecolor=navy, lw=1.5, s=41, zorder=5)
    a.set_xlabel('Fock cutoff per mode  $c$', labelpad=8)
    a.set_ylabel('Population coordinate  $x$', labelpad=8)
    a.annotate(f'{observed[-1]:.3f}', (7, observed[-1]), xytext=(3, -29),
               textcoords='offset points', ha='right', color=blue, weight='bold',
               bbox=dict(facecolor='white', edgecolor='none', pad=1))
    a.annotate(f'{ordinary[-1]:.3f}', (7, ordinary[-1]), xytext=(3, -22),
               textcoords='offset points', ha='right', color=rust, weight='bold')
    b.set(xlim=(.525, 1.018), ylim=(9.65, 16.4), xticks=np.arange(.6, 1.01, .1),
          yticks=np.arange(10, 17))
    b.set_xlabel('Population coordinate  $x$', labelpad=8)
    b.set_ylabel(r'Effective dimension  $D_{\mathrm{eff}}$', labelpad=8)
    c.set_facecolor('#f2f6f8')
    c.spines['left'].set_visible(False)
    c.set_xlim(-.58, 1.58)
    c.tick_params(left=False, labelleft=False)
    c.set_xticks([0, 1], ['Square root', 'Thermal'], fontsize=10)
    c.set_xlabel('Midpoint ± half-width', labelpad=9)
    for i, color in enumerate([blue, rust]):
        x = xs[i]
        end = d[1] + (1-x[1])*(d[1]-d[0])/(x[1]-x[0])
        center, spread = (end+d[1])/2, abs(end-d[1])/4
        b.plot(x, d, color=color, lw=2.4, marker='o', ms=6)
        b.plot([x[1], 1], [d[1], end], color=color, lw=1.5, ls=(0, (4, 3)))
        b.scatter([1], [end], marker='x', color=color, s=44, lw=1.6)
        c.errorbar(i, center, yerr=spread, fmt='D', ms=7, lw=2, capsize=6, capthick=2, color=color)
        c.text(i, center+spread+.24, f'{center:.3f}\n± {spread:.3f}', color=color,
               fontsize=11, ha='center', va='bottom', weight='bold',
               bbox=dict(facecolor='#f2f6f8', edgecolor='none', pad=1))
        if i == 0:
            np.testing.assert_allclose([center, spread], [archived, width], atol=1e-7, rtol=0)
    c.scatter([0], [archived], facecolor='white', edgecolor=navy, lw=1.6, s=54, zorder=5)
    for j, y in enumerate(d):
        b.text(.755, y, f'$c={6+j}$    {y:.3f}', fontsize=10.4, color=navy, ha='center', va='center',
               bbox=dict(facecolor='white', edgecolor='none', pad=2))
    fig.text(.028, .073, 'Dashed lines extend the last two values to $x=1$. The midpoint lies '
             'between the last value and the extrapolation.', color=navy, fontsize=10.5)
    fig.text(.028, .029, 'Bars show one quarter of that separation.   •   Clos et al. (2016), '
             'arXiv:1509.07712v2 and the July 17, 2015 numerical tables.', color=gray, fontsize=10.2)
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
