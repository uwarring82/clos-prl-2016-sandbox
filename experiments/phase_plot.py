# SPDX-License-Identifier: MIT
"""Plot the measured phase intervals and the exploratory grid shifts.

OpenAI Codex, 2026-12-18. Run python -I experiments/phase_plot.py OUTPUT.png.
"""
import argparse
from hashlib import sha256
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
FOLDER = ROOT/'results/phase'


def plot(output):
    data = (FOLDER/'run.json').read_bytes()
    follow = json.loads((FOLDER/'shifts.json').read_bytes())
    if follow['run_sha256'] != sha256(data).hexdigest():
        raise ValueError('Different start-phase results')
    case, shift = json.loads(data)['cases'][0], follow['cases'][0]
    short, long = case['lengths']
    if (case['cutoff'], case['rate'], short['length'], long['length']) != (30, 64, 60, 72):
        raise ValueError('Unexpected primary setting')
    if len(short['runs']) != 7 or long['bounds']['max_upper'] >= -.001:
        raise ValueError('Recheck caption')
    ink, gray = '#132f45', '#496175'
    teal, copper, pale = '#007883', '#b8481c', '#d2e4e6'
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(13, 7.1))
    a = fig.add_axes([.174, .276, .32, .402])
    b = fig.add_axes([.627, .276, .338, .402])
    fig.text(.028, .925, 'Whole-period starts miss six of seven reversal intervals at 60 periods',
             fontsize=17, weight='bold')
    fig.text(.028, .866, 'One ion    /    A reversal requires the spin SD at +0.70 MHz to exceed '
             'that at zero detuning by more than 0.001. At 72 periods no start qualifies.',
             color=gray, fontsize=10.6)
    fig.text(.028, .784, 'A    Which phases catch each interval?', fontsize=13.2, weight='bold')
    fig.text(.028, .732, 'Start interval in periods', color=gray, fontsize=10)
    fig.text(.561, .784, 'B    How many intervals does a grid catch?', fontsize=13.2, weight='bold')
    fig.text(.563, .732, 'Starts per period', color=gray, fontsize=10)
    for axis in (a, b):
        axis.set_axisbelow(True)
        axis.grid(axis='x', color='#e1e9ed', lw=.9)
        axis.tick_params(axis='y', length=0, pad=10)
    labels = []
    for i, row in enumerate(shift['intervals']):
        start, stop = np.mean(row['entry']), np.mean(row['exit'])
        labels.append(f'{start:,.2f} – {stop:,.2f}')
        for k in range(int(start), int(stop)+1):
            lo, hi = max(0, start-k), min(1, stop-k)
            a.barh(6-i, hi-lo, left=lo, height=.42, color=teal)
    a.set(xlim=(-.015, 1.015), ylim=(-.65, 6.65))
    a.set_xticks(np.arange(5)/4, ['0', '¼', '½', '¾', '1'])
    a.set_yticks(range(6, -1, -1), labels, fontsize=10.1)
    a.axvline(0, color=copper, lw=1.6)
    a.scatter([0], [6], s=75, color=copper, ec='white', zorder=4)
    a.set_xlabel('Fractional offset from an integer start', labelpad=9)
    a.text(.016, 1.085, 'Integer start', color=copper, fontsize=10, transform=a.transAxes)
    a.text(.506, 1.085, 'Reversal phases', color=teal, fontsize=10, transform=a.transAxes)
    grids = [row for row in shift['grids'] if row['divisions'] <= 32]
    for i, row in enumerate(grids):
        lo, hi = row['min_hits_bounds'], row['max_hits_bounds']
        if lo[0] != lo[1] or hi[0] != hi[1]:
            raise ValueError('Ambiguous range')
        y = 5-i
        b.hlines(y, lo[0], hi[1], color=pale, lw=10)
        b.vlines([lo[0], hi[1]], y-.14, y+.14, color=teal, lw=2)
        b.scatter(row['original_grid_hits'][0], y, color=copper, s=90, ec='white', zorder=4)
    b.set(xlim=(.5, 7.5), ylim=(-.55, 5.55), xticks=range(1, 8))
    b.set_yticks(range(5, -1, -1), [str(row['divisions']) for row in grids])
    b.set_xlabel('Reversal intervals detected out of seven', labelpad=9)
    b.legend([Line2D([], [], marker='o', ls='', color=copper, ms=8),
              Line2D([], [], color=teal, lw=3)],
             ['Zero offset', 'Range over all offsets'], loc='lower right',
             bbox_to_anchor=(1.03, 1.025), ncol=2, frameon=False, handlelength=1.1,
             columnspacing=1.2, fontsize=9.8)
    fig.text(.028, .121, 'A    Read vertically at any offset. The first interval crosses period 120, '
             'so its two segments belong to one reversal. Endpoints are rounded.',
             fontsize=10.4)
    fig.text(.028, .064, 'B    Exploratory phase shifts. A spacing of 1/32 period catches all seven '
             'at any offset in this model. Each window still contains 64 samples per period.',
             color=gray, fontsize=10.2)
    fig.savefig(output, facecolor='white', dpi=165)
    plt.close(fig)
    subprocess.run([sys.executable, '-I', ROOT/'tools/strip_png_text.py', output], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix.lower() != '.png':
        parser.error('Choose an unused .png path')
    plot(args.output)
