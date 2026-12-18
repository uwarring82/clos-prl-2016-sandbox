# SPDX-License-Identifier: MIT
"""Replot the independent outer-tick extraction. OpenAI Codex, 2026-12-18."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def plot(output):
    data = json.loads((ROOT/'results/review/fig4.json').read_text())
    stats = data['regressions']['archive']
    n, _, d, _, z = np.array([r for r in data['fit_rows'] if r[2] <= 25]).T
    if len(n) != 51 or stats['settings'] != 38:
        raise ValueError('Check sample labels')
    ink, gray = '#132f48', '#485f70'
    colors = ['#715088', '#0876a4', '#ba591f', '#008375', '#ac395e']
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#a5b7c1'})
    fig = plt.figure(figsize=(12, 6.6))
    a = fig.add_axes([.081, .275, .395, .462])
    b = fig.add_axes([.576, .275, .395, .462])
    fig.text(.028, .923, 'How much of the Figure 4 trend survives at fixed ion count?',
             weight='bold', fontsize=17)
    fig.text(.028, .861, '51 symbols at 38 settings   ·   Archived effective dimension ≤ 25',
             fontsize=11, color=gray)
    for left, tag, title, key in [(.028, 'A', 'Pooled data', 'pooled'),
                                  (.524, 'B', 'Within ion counts', 'within')]:
        fig.text(left, .786, f'{tag}    {title}', weight='bold', fontsize=13.5)
        fig.text(left+.398, .786, f"p = {stats[key]:.3f}", ha='center',
                 fontsize=13, weight='bold')
    for ax in (a, b):
        ax.grid(axis='y', color='#dbe4e9', linewidth=.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=3, pad=5)
    a.set(xscale='log', yscale='log', xlim=(1.87, 25), ylim=(.062, .304))
    xt = [2, 3, 5, 10, 15, 25]
    yt = [.07, .10, .15, .20, .30]
    a.set_xticks(xt, [str(v) for v in xt])
    a.set_yticks(yt, [f'{v:.2f}' for v in yt])
    a.minorticks_off()
    a.set_xlabel(r'Effective dimension  $D$', labelpad=7)
    a.set_ylabel(r'Spin fluctuation  $\delta$', labelpad=7)
    b.set(xlim=(-.50, .50), ylim=(-.34, .27), yticks=np.arange(-3, 3)/10)
    b.set_xlabel(r'$\ln D$  minus mean $\ln D$ for this ion count', labelpad=7)
    b.set_ylabel(r'Within-group deviation in $\ln\delta$', labelpad=7)
    b.axvline(0, color='#acbfc9', lw=1, zorder=1)
    b.axhline(0, color='#acbfc9', lw=1, zorder=1)
    x, y = np.log(d), np.log(z)
    d0 = np.array([min(d), max(d)])
    a.plot(d0, np.exp(y.mean()-stats['pooled']*(np.log(d0)-x.mean())), color=ink, lw=1.6)
    xc, yc = x.copy(), y.copy()
    handles = []
    for i, (color, marker) in enumerate(zip(colors, 'os^DP'), 1):
        m = n == i
        xc[m] -= x[m].mean()
        yc[m] -= y[m].mean()
        style = dict(marker=marker, fc=color, ec='white', s=58, lw=.8, zorder=3)
        handles.append(a.scatter(d[m], z[m], **style, label=str(i)))
        b.scatter(xc[m], yc[m], **style)
    span = np.array([min(xc), max(xc)])
    b.plot(span, -stats['within']*span, color=ink, lw=1.6)
    fig.legend(handles=handles, loc='center right', bbox_to_anchor=(.98, .87), ncol=5,
               handlelength=1, handletextpad=.3, columnspacing=1.25, frameon=False)
    fig.text(.733, .861, 'Ions', weight='bold')
    fig.text(.028, .113, f"Only {100*stats['fraction_within']:.2f}% of the variation in log D "
             f"remains within ion counts. Four ions account for "
             f"{100*stats['groups']['4']['share']:.1f}% of that remainder.", weight='bold')
    fig.text(.028, .052, 'Lines show descriptive log–log fits with slope −p and equal weight '
             'per symbol. Bars omitted.   •   Clos et al. (2016), arXiv:1509.07712v2.',
             color=gray, fontsize=10)
    fig.savefig(output, dpi=175, facecolor='white')
    plt.close(fig)
    subprocess.run([sys.executable, '-I', ROOT/'tools/strip_png_text.py', output], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix.lower() != '.png':
        parser.error('Choose an unused .png path')
    plot(args.output)
