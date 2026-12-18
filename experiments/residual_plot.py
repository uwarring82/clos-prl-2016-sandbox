# SPDX-License-Identifier: MIT
"""Plot the signed variance contributions and sampled interval counts.

OpenAI Codex, 2026-12-18. Run python -I experiments/residual_plot.py OUTPUT.png.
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
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'results/residual'


def contributions(point):
    z, p = point['zero'], point['plus']
    main = p['extension'][0]['value']
    plus, zero = p['centered'], z['centered']
    terms = [main, plus['difference']-main, -zero['difference'],
             plus['sum']-zero['sum']+plus['offset']-zero['offset']]
    predicted = p['reference']+p['frozen']-z['reference']
    if abs(predicted+sum(terms)-(p['variance']-z['variance'])) > 1e-8:
        raise ValueError('Inconsistent variance decomposition')
    return np.array(terms)*1000, (point['boundary']-predicted)*1000


def plot(output):
    record = json.loads((FOLDER/'run.json').read_bytes())
    grid = json.loads((FOLDER/'grid.json').read_bytes())
    case, first = record['cases'][0], grid['cases'][0]
    points = case['points']
    one, three = first['without_29'], first['without_three']
    if (record['parent_sha256'] != grid['reversal_sha256'] or len(points) != 8
            or any((r['cutoff'], r['rate']) != (30, 64) for r in (case, first))
            or [one['surviving'], three['surviving'], one['new'], three['new']] != [49, 15, 0, 16]):
        raise ValueError('Recheck figure labels')
    ink, gray = '#122f43', '#496175'
    colors = ['#006f77', '#70beb7', '#db873f', '#bdcddb']
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(14, 8.15))
    fig.text(.028, .93, 'Subtracting the 29.29 kHz term leaves two of seven reversal intervals',
             fontsize=18, weight='bold')
    fig.text(.028, .875, 'One ion    /    60 Rabi periods    /    The 29.29 kHz term raises the detuned '
             'variance at every peak. Resonant beats oppose the false alarm.', color=gray, fontsize=11.2)
    fig.text(.028, .804, 'A    What the three beats leave out', fontsize=13.4, weight='bold')
    fig.text(.655, .804, 'B    Starts that still reverse', fontsize=13.4, weight='bold')
    a = fig.add_axes([.152, .246, .465, .454])
    b = fig.add_axes([.652, .246, .315, .454])
    y = np.array([7, 6, 5, 4, 3, 2, 1, -.4])
    for axis in (a, b):
        axis.set_ylim(-.9, 7.5)
        axis.axhline(.3, color='#b6c8cf', lw=.9)
    a.set_xlim(-1.06, 5.35)
    a.set_xticks(np.arange(-1, 6))
    a.set_yticks(y, [f"{i+1}     {p['start']:,.2f}" if i < 7 else f"Alarm     {p['start']:,.2f}"
                     for i, p in enumerate(points)], fontsize=10.4)
    a.tick_params(axis='y', length=0, pad=10)
    a.set_axisbelow(True)
    a.grid(axis='x', color='#d9e3e8', lw=.6)
    a.axvline(0, color='#496175', lw=.85, zorder=1)
    a.set_xlabel('Correction to detuned minus resonant spin variance  (×10⁻³)', labelpad=9)
    for row, point in zip(y, points, strict=True):
        terms, boundary = contributions(point)
        left = right = 0.
        for value, color in zip(terms, colors, strict=True):
            a.barh(row, value, left=right if value > 0 else left, color=color, height=.54)
            right += max(value, 0)
            left += min(value, 0)
        a.vlines(boundary, row-.36, row+.36, color=ink, lw=1.5, zorder=3)
        a.scatter(sum(terms), row, color=ink, edgecolor='white', lw=.7, s=35, zorder=4)
    legend = [Patch(color=c, label=l) for c, l in zip(colors,
              ['29.29 kHz', 'Other detuned beats', 'Resonant beats', 'Sums and offset'], strict=True)]
    legend.extend([Line2D([], [], color=ink, marker='o', ls='', label='Net correction'),
                   Line2D([], [], color=ink, marker='|', ms=12, mew=1.5, ls='', label='Required')])
    fig.legend(handles=legend, loc='center left', bbox_to_anchor=(.021, .742),
               frameon=False, handlelength=1, ncol=3, fontsize=10, columnspacing=2)
    b.set_xlim(-.5, 2.5)
    b.axis('off')
    for col, (name, counts) in enumerate([
            ('Full', first['original']), ('Drop 29.29', one['by_interval']),
            ('Drop three', three['by_interval'])]):
        b.text(col, 8.18, name, ha='center', color=gray, fontsize=10.6, weight='bold')
        for row, count in zip(y[:7], counts, strict=True):
            b.text(col, row, str(count), ha='center', va='center', fontsize=12,
                   weight='bold' if count else 'normal', color=ink if count else '#768995')
        b.text(col, -.4, str(sum(counts)), ha='center', va='center', fontsize=13, weight='bold',
               color=colors[0])
    b.text(-.31, -.4, 'Total', va='center', ha='right', color=colors[0], fontsize=10.4)
    fig.text(.658, .191, 'Totals count starts in the seven original intervals.', fontsize=10.1, color=gray)
    fig.text(.028, .108, 'A    Labels give peak starts in periods. The dot must lie to the right of '
             'the tick for a reversal. The alarm at 121.84 used a fixed resonant SD.', fontsize=10.6)
    fig.text(.028, .054, 'B    Subtracting the 29.29, 58.13 and 41.37 kHz terms also creates '
             '16 new positive starts near period 2,476.23 outside the original intervals.', fontsize=10.4, color=gray)
    fig.savefig(output, facecolor='white', dpi=160)
    plt.close(fig)
    subprocess.run([sys.executable, '-I', ROOT/'tools/strip_png_text.py', output], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix.lower() != '.png':
        parser.error('Choose an unused .png path')
    plot(args.output)
