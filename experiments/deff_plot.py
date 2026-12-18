# SPDX-License-Identifier: MIT
"""Redraw the one-ion comparison from the signed run records without external data.

This is a new plot. Prepared by OpenAI Codex, 2026-12-18.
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
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / 'results/deff'


def plot(output):
    curves = json.loads((RESULTS/'replay.json').read_text())['one_ion']
    symbols = json.loads((RESULTS/'figure.json').read_text())['one_ion']
    x, archive, p4, full, _ = np.array(curves['rows']).T
    used = np.isin(x, np.array(symbols['rows'])[:, 0])
    diff = full-p4
    peak = np.argmax(abs(diff))
    navy, blue, rust, gray = '#162e42', '#007788', '#af481b', '#52697a'
    plt.rcParams.update({'font.size': 11, 'text.color': navy, 'axes.labelcolor': navy,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#a7b9c3'})
    fig, (a, b) = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True,
                               gridspec_kw={'height_ratios': [1.65, 1]})
    fig.subplots_adjust(left=.115, right=.95, top=.816, bottom=.173, hspace=.12)
    fig.text(.067, .943, 'Which calculation reproduces the one-ion sweep?',
             fontsize=18, weight='bold')
    fig.text(.067, .895, 'Clos et al. (2016)    /    Fig. 4 inputs    /    July 17 archive    /    '
             '19 detunings at $n_c=20$', fontsize=12, color=gray)
    for ax in (a, b):
        ax.grid(axis='y', color='#dbe4e9', linewidth=.8)
        ax.set_axisbelow(True)
        ax.set_xlim(-.043, 1.84)
        ax.tick_params(length=3, pad=5)
    a.plot(x, full, color=rust, lw=2, marker='.', ms=5, label='Finite exponential')
    a.plot(x, p4, color=blue, lw=2.3, label='Fourth-order polynomial')
    a.scatter(x, archive, edgecolor=navy, lw=1.3, facecolor='white', s=32,
              label='Archive', zorder=5)
    a.set_ylabel('Effective dimension  $D_{\\mathrm{eff}}$', labelpad=11)
    a.set_ylim(1.13, 3.03)
    a.set_yticks([1.2, 1.6, 2., 2.4, 2.8])
    a.legend(frameon=False, loc='upper right', fontsize=10.4)
    a.annotate('At zero detuning\n2.85726   fourth order\n2.90069   exponential',
               xy=(0, p4[0]), xytext=(.08, 1.65), fontsize=10.6,
               arrowprops=dict(arrowstyle='-', color=gray, shrinkB=6,
                               connectionstyle='angle,angleA=180,angleB=90,rad=4'))
    b.axhline(0, color=gray, linewidth=1)
    b.vlines(x, 0, diff, color='#acbfc9', linewidth=1.4)
    b.scatter(x[used], diff[used], color=blue, s=33, zorder=3, label='Shown in Fig. 4(b)')
    b.scatter(x[~used], diff[~used], facecolor='white', edgecolor=gray, s=33, zorder=3,
              label='Other sweep settings')
    b.set_ylim(-.065, .192)
    b.set_yticks([-.05, 0., .05, .10, .15])
    b.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    b.set_xticks(np.arange(0., 1.81, .2))
    b.set_ylabel('Exponential\nminus fourth order', labelpad=10)
    b.set_xlabel('Detuning  $\\omega_z/(2\\pi)$  (MHz)', labelpad=8)
    b.annotate(f'Largest shift   +{diff[peak]:.4f}', xy=(x[peak], diff[peak]),
               xytext=(1.23, .153), color=navy, fontsize=10.4,
               arrowprops=dict(arrowstyle='-', color=gray, shrinkB=6))
    b.legend(loc='upper left', frameon=False, fontsize=10.4)
    fig.text(.067, .055, 'The polynomial reproduces all 19 archived values to three decimals. '
             'Lines connect computed points.', fontsize=10.3, color=gray)
    fig.text(.067, .024, 'Source  •  July 2015 numerical tables and arXiv:1509.07712v2. '
             'The 13 plotted markers span 11 distinct detunings.', fontsize=9.6, color=gray)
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
