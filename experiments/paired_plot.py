# SPDX-License-Identifier: MIT
"""Plot paired one-ion SD differences. OpenAI Codex, 2026-12-18."""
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

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT/'results/paired'


def plot(output):
    data = (FOLDER/'run.json').read_bytes()
    run = json.loads(data)
    extra = json.loads((FOLDER/'followup.json').read_bytes())
    if extra['run_sha256'] != sha256(data).hexdigest():
        raise ValueError('Different source data')
    band = run['settings']['tie_band']
    x, _, _, d = np.array(run['primary']['rows']).T
    ref, = (c['long_difference'] for c in run['numerics']['cases']
            if (c['cutoff'], c['rate']) == (30, 64))
    if ref >= -band or len(x) != 256 or sum(d > band) != 87:
        raise ValueError('Check sample and labels')
    ink, gray = '#142e43', '#496175'
    yes, no, tie = '#b3471c', '#007583', '#654991'
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.edgecolor': '#aebfca'})
    fig = plt.figure(figsize=(12.6, 6.6))
    a = fig.add_axes([.09, .26, .425, .443])
    b = fig.add_axes([.614, .26, .246, .443])
    fig.text(.028, .923, 'The ordering reverses in 87 of 256 matched 12-period windows',
             fontsize=17, weight='bold')
    fig.text(.028, .859, 'One ion   ·   Difference in temporal spin SD at +0.70 MHz minus '
             'that at zero detuning   ·   A positive difference above 0.001 is a reversal.',
             color=gray, fontsize=10.8)
    for left, title, caption in [
        (.028, 'A    Consecutive windows', 'Each point compares the two traces over the same interval.'),
        (.562, 'B    Varying the observation length', 'All integer starts, including overlapping windows.')]:
        fig.text(left, .786, title, fontsize=13.2, weight='bold')
        fig.text(left, .739, caption, color=gray, fontsize=10.5)
    a.set(xlim=(-50, 3120), ylim=(-.13, .11))
    a.set_xticks([1, 768, 1536, 2304, 3072], ['1', '768', '1,536', '2,304', '3,072'])
    a.set_xlabel('Window start in Rabi periods', labelpad=8)
    a.set_ylabel('Difference in spin SD', labelpad=8)
    a.set_axisbelow(True)
    a.grid(axis='y', color='#d7e1e6', lw=.8)
    a.axhspan(-band, band, color='#d2c8e5')
    a.axhline(ref, lw=1.2, color=ink, ls=(0, (4, 3)))
    for mask, color, marker in [(d > band, yes, 'o'), (d < -band, no, 'o'),
                                 (abs(d) <= band, tie, 'D')]:
        a.scatter(x[mask], d[mask], s=21 if color != tie else 46,
                  fc=color, marker=marker, ec='white', lw=.45, zorder=3)
    b.set(xlim=(-.153, .113), ylim=(-.5, 3.5))
    b.set_yticks([3, 2, 1, 0], ['12', '48', '192', '768'])
    b.set_ylabel('Length in periods', labelpad=7)
    b.set_xticks([-.10, -.05, 0, .05, .10])
    b.set_xlabel('Difference in spin SD', labelpad=8)
    b.axvspan(-band, band, color='#d2c8e5')
    b.axvline(ref, lw=1.2, color=ink, ls=(0, (4, 3)))
    b.text(1.065, 1.014, 'Reversals', transform=b.transAxes, fontsize=10, weight='bold')
    for j, (row, group) in enumerate(zip(extra['ranges'], run['durations'], strict=True)):
        if row['length'] != group['length']:
            raise ValueError('Mismatched lengths')
        bot, top = row['minimum'], row['maximum']
        y = 3-j
        b.hlines(y, bot, min(top, -band), color=no, lw=3)
        if top > band:
            b.hlines(y, band, top, color=yes, lw=3)
        for end in (bot, top):
            b.vlines(end, y-.08, y+.08, color=no if end < 0 else yes, lw=1.6)
        b.scatter(row['median'], y, s=46, fc=ink, ec='white', lw=.8, zorder=4)
        counts = group['integer_starts']
        b.text(1.065, y, f"{counts['positive']} / {counts['pairs']:,}", va='center',
               transform=b.get_yaxis_transform(), weight='bold', fontsize=10.5)
    fig.text(.028, .123, f'Dashed lines mark the 3,072-period difference ({ref:.5f}).  '
             'The shaded band marks near-ties (±0.001).'.replace('(-', '(−'),
             fontsize=10.7)
    fig.text(.028, .065, 'B    Horizontal segments span the observed minimum and maximum. '
             'Dots mark medians. The windows share samples, so counts are descriptive.',
             color=gray, fontsize=10.2)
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
