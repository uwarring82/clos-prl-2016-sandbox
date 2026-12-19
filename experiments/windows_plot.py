# SPDX-License-Identifier: MIT
"""Plot the frozen one-ion study from its saved record. OpenAI Codex, 2026-12-18."""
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
    run = json.loads((ROOT/'results/windows/run.json').read_text())
    cfg = run['settings']
    lengths = cfg['length_periods']
    ink, gray = '#142e43', '#496175'
    colors = ['#006f82', '#af451c', '#6b5395']
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#aebfca'})
    fig = plt.figure(figsize=(12, 6.4))
    a = fig.add_axes([.08, .252, .46, .456])
    b = fig.add_axes([.64, .252, .33, .456])
    fig.text(.028, .918, 'Observation time changes the ordering of spin fluctuations',
             weight='bold', fontsize=17)
    fig.text(.028, .852, 'One ion   ·   Unitary evolution   ·   64 samples per Rabi period'
             '   ·   Fock levels 0–30', color=gray)
    for left, title, caption in [
        (.028, 'A    Nested windows', 'All five windows start one Rabi period after preparation.'),
        (.589, 'B    Moving the start time', '256 consecutive blocks of 12 periods each.')]:
        fig.text(left, .776, title, weight='bold', fontsize=13.4)
        fig.text(left, .729, caption, color=gray, fontsize=10.4)
    for ax in (a, b):
        ax.set_ylim(.11, .399)
        ax.set_yticks(np.arange(15, 40, 5)/100)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#d7e1e6', lw=.8)
        ax.tick_params(length=3, pad=5)
    a.set_ylabel(r'Temporal sample SD of $\langle\sigma_z\rangle$', labelpad=8)
    a.set_xlabel('Observation length in Rabi periods', labelpad=8)
    a.set_xscale('log', base=4)
    a.set_xlim(9, 4400)
    a.set_xticks(lengths, [f'{t:,}' for t in lengths])
    a.minorticks_off()
    b.set_xlim(-.48, 2.48)
    b.set_xlabel('Detuning (MHz)', labelpad=8)
    b.set_xticks([0, 1, 2], ['0', '+0.70', '+1.40'])
    for j, (result, color, marker) in enumerate(zip(run['results'], colors, 'os^', strict=True)):
        case, = (r for r in result['cases'] if r['cutoff'] == cfg['primary_cutoff'])
        series, = (s for s in case['series'] if s['rate'] == cfg['primary_samples_per_period'])
        sd = [w['sd'] for w in series['windows']]
        label = ['0 MHz', '+0.70 MHz', '+1.40 MHz'][j]
        a.plot(lengths, sd, color=color, marker=marker, ms=8, mec='white', mew=.9,
               lw=2, label=label)
        low, p10, mid, p90, high = case['blocks']['min_p10_p50_p90_max']
        b.vlines(j, low, high, color=color, lw=1.6)
        b.hlines([low, high], j-.055, j+.055, color=color, lw=1.6)
        b.vlines(j, p10, p90, color=color, lw=16, alpha=.34)
        b.hlines(mid, j-.084, j+.084, color=ink, lw=2)
        b.scatter(j, sd[0], s=74, color=color, marker=marker, edgecolors='white', zorder=5)
    a.legend(frameon=False, loc='upper center', ncol=3, columnspacing=1.55,
             handletextpad=.45, borderaxespad=.55, fontsize=10.5)
    fig.text(.028, .105, 'At +0.70 MHz the first 12 periods give a larger SD than at zero '
             'detuning. The order reverses in all four longer windows.', weight='bold', fontsize=10.8)
    fig.text(.028, .047, 'B    Symbols mark the first block. Shading spans the 10th to 90th '
             'percentiles, dark ticks show medians and whiskers show the full range.',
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
