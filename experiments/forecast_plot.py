# SPDX-License-Identifier: MIT
"""Plot the prospective scores and the separate local check. OpenAI Codex, 2026-12-18."""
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
FOLDER = ROOT/'results/forecast'


def plot(output):
    record = (FOLDER/'scores.json').read_bytes()
    scores = json.loads(record)
    audit = json.loads((FOLDER/'miss.json').read_bytes())
    frozen = (FOLDER/'predictions.json').read_bytes()
    if (audit['scores_sha256'] != sha256(record).hexdigest()
            or scores['predictions_sha256'] != sha256(frozen).hexdigest()):
        raise ValueError('Different source records')
    case = scores['cases'][0]
    detail = audit['cases'][0]
    if any((r['cutoff'], r['rate']) != (30, 64) for r in (case, detail)):
        raise ValueError('Expected primary setting')
    cfg = json.loads(frozen)['settings']
    x, full, proxy = np.array(detail['neighbors']).T
    band = 1000*cfg['tie_band_sd']
    full, proxy = 1000*full, 1000*proxy
    ink, gray = '#132f45', '#496175'
    teal, copper, slate = '#007883', '#b8481c', '#8399aa'
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(13, 6.85))
    a = fig.add_axes([.083, .286, .374, .394])
    b = fig.add_axes([.61, .286, .351, .394])
    fig.text(.028, .925, 'Three-beat forecasts across four observation lengths',
             fontsize=18, weight='bold')
    fig.text(.028, .862, 'One ion    /    +0.70 MHz compared with zero detuning    /    '
             '3,001 matched centers per length    /    64 samples per bare Rabi period',
             color=gray, fontsize=11)
    fig.text(.028, .778, 'A    Spread error on the four test lengths', fontsize=13.2, weight='bold')
    fig.text(.539, .778, 'B    Missed reversal at 60 periods', fontsize=13.2, weight='bold')
    fig.text(.539, .729, 'Exploratory check in steps of 1/64 period around start 120',
             color=gray, fontsize=10.4)

    y = np.arange(3, -1, -1)
    a.set_axisbelow(True)
    a.grid(axis='x', color='#dde6ea')
    a.set_ylim(-.54, 3.60)
    a.set_xlim(0, 54)
    a.axvline(cfg['relative_error_limit']*100, color=ink, ls=(0, (3, 3)), lw=1.35)
    a.text(11.25, 3.4, '10% goal', fontsize=9.6, va='center')
    for key, name, color, dy in [('relative_error', 'Three beats', teal, .16),
                                 ('baseline_error', 'Inverse length', slate, -.16)]:
        vals = [100*abs(r['scores'][key]) for r in case['lengths']]
        bars = a.barh(y+dy, vals, height=.245, color=color, label=name)
        a.bar_label(bars, labels=[f'{v:.2f}%' for v in vals], padding=5, size=9.8,
                    weight='bold', color=teal if color == teal else gray)
    a.legend(loc='lower left', bbox_to_anchor=(-.025, 1.01), ncol=2, frameon=False,
             fontsize=10.4, handlelength=1.4)
    a.set_yticks(y, [str(row['length']) for row in case['lengths']])
    a.set_ylabel('Length in periods', labelpad=9)
    a.set_xlabel('Absolute relative error in spread (%)', labelpad=9)
    a.tick_params(axis='y', length=0, pad=9)

    b.set(xlim=(119, 121), ylim=(-8, 4.8), yticks=np.arange(-8, 5, 2))
    b.set_xticks(np.arange(119, 121.01, .5), ['119', '119.5', '120', '120.5', '121'])
    b.grid(axis='y', color='#dde6ea')
    b.set_axisbelow(True)
    b.axhspan(-band, band, color='#e8eef0')
    b.axhline(band, color=gray, lw=1, ls=(0, (4, 3)))
    b.axvline(120, color=gray, lw=1, ls=(0, (3, 3)))
    b.plot(x, full, color=ink, lw=2.2)
    b.scatter(x[full > band], full[full > band], color=copper, s=12, zorder=4)
    b.plot(x, proxy, color=teal, lw=2.5)
    b.text(119.04, 3.05, 'Full model', size=10.5, color=ink, weight='bold')
    b.text(120.18, -.03, 'Near-tie', size=9.7, color=gray, va='center')
    b.text(119.04, -4.7, 'SD proxy', size=10.5, color=teal, weight='bold')
    for z, color, xytext in [(full, copper, (-.09, .78)), (proxy, teal, (-.09, -.84))]:
        point = z[x == 120].item()
        b.scatter(120, point, s=58, fc=color, ec='white', zorder=5)
        b.text(120+xytext[0], point+xytext[1], f'{point:+.2f}'.replace('-', '−'),
               color=color, size=10, weight='bold', ha='right', va='center')
    b.tick_params(axis='y', length=0, pad=7)
    b.set_xlabel('Window start in Rabi periods', labelpad=9)
    b.set_ylabel('Difference in spin SD (×10⁻³)', labelpad=7)

    fig.text(.028, .127, 'A    Spread is the standard deviation of the variance difference across positions. '
             'Mean absolute error relative to that spread was 2.63% for three beats.',
             fontsize=10.2)
    fig.text(.028, .068, 'B    Orange points exceed the reversal threshold of +0.001. '
             'The full model exceeds it at 41 of 129 local starts. The proxy stays below the near-tie band.',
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
