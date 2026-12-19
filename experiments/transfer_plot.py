# SPDX-License-Identifier: MIT
"""Plot the frozen test on the later block. OpenAI Codex, 2026-12-18."""
import argparse
from hashlib import sha256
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
FOLDER = ROOT/'results/transfer'


def ticks(run, q):
    a, b = [round(run[key]*q) for key in ('first', 'last')]
    return set(range(a, b+1))


def plot(output):
    scores = json.loads((FOLDER/'scores.json').read_bytes())
    raw = (FOLDER/'predictions.json').read_bytes()
    if sha256(raw).hexdigest() != scores['predictions_sha256']:
        raise ValueError('Different numerical predictions')
    cfg = scores['settings']
    short, long = scores['cases'][0]['lengths']
    actual = short['actual']['runs']
    m = {a['k']: a for a in short['models']}
    if (cfg['primary_k'] != 32 or cfg['primary_setting'] != [30, 64] or
            cfg['divisions'] != 128 or short['length'] != 60 or len(actual) != 5 or
            m[32]['hits'] != 162 or m[32]['misses'] != 20 or m[32]['false_alarms'] != 3 or
            m[32]['runs_hit'] != 5 or long['actual']['counts'][2] or scores['primary_decision'] != 'fail'):
        raise ValueError('Check labels and caption')
    forecast, = (r['prediction'] for r in json.loads(raw)['cases'] if
                 [r['cutoff'], r['rate']] == cfg['primary_setting']
                 and r['length'] == 60 and r['k'] == cfg['primary_k'])
    ink, gray = '#132f45', '#496175'
    teal, copper, violet = '#007982', '#cb551b', '#7458aa'
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(13.8, 7.4))
    fig.text(.028, .925, 'The 32-line model found all five intervals but fell two starts short of 90% recall',
             weight='bold', fontsize=16.5)
    fig.text(.028, .862, 'One ion    /    60-period windows    /    Later block from period 3,073 to 6,145    /    '
             '64 samples per period inside each window', fontsize=11, color=gray)
    a = fig.add_axes([.138, .272, .352, .403])
    b = fig.add_axes([.62, .272, .344, .403])
    fig.text(.028, .777, 'A    Where the 32-line prediction differs', fontsize=13.2, weight='bold')
    fig.text(.551, .777, 'B    Detection by lines per detuning', fontsize=13.2, weight='bold')
    for axis in (a, b):
        axis.set_axisbelow(True)
        axis.grid(axis='x', color='#dbe5e9', lw=.7)
        axis.tick_params(axis='y', length=0, pad=8)
    q = cfg['divisions']
    labels = []
    counts = np.zeros(3, int)
    for i, (true, pred) in enumerate(zip(actual, forecast['runs'], strict=True)):
        start = true['peak']['start']
        labels.append(f'{start:,.3f}')
        x, y = ticks(true, q), ticks(pred, q)
        if not x & y:
            raise ValueError('Plot needs one prediction per true interval')
        for k, (group, color) in enumerate(zip((x & y, x-y, y-x), (teal, copper, violet), strict=True)):
            counts[k] += len(group)
            for pos in group:
                a.barh(4-i, 1, left=pos-round(start*q)-.5, height=.44, color=color, lw=0)
    if counts.tolist() != [m[32][key] for key in ('hits', 'misses', 'false_alarms')]:
        raise ValueError('Plotted groups differ from scores')
    a.axvline(0, color=ink, lw=.9, ls=':', zorder=3)
    a.set(xlim=(-53, 24), ylim=(-.55, 4.55), xticks=np.arange(-50, 21, 10))
    a.set_yticks(range(4, -1, -1), labels)
    a.set_xlabel('Start relative to the full-model peak  (steps of 1/128 period)', fontsize=10.4, labelpad=10)
    fig.text(.028, .709, 'Peak start', fontsize=10.3, color=gray)
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip((teal, copper, violet),
               ('162 hits', '20 misses', '3 false alarms'), strict=True)], frameon=False,
               loc='center left', bbox_to_anchor=(.127, .714), ncol=3, fontsize=10,
               columnspacing=1.5, handlelength=1.1)
    target = 100*cfg['min_recall']
    b.axhspan(.55, 1.45, color='#ebf3f5', zorder=0)
    b.axvline(target, color=copper, lw=1.3, ls='--')
    b.set(xlim=(15, 103), ylim=(-.55, 3.55), xticks=[20, 40, 60, 80, 90, 100])
    b.set_yticks([3, 2, 1, 0], ['8', '16', '32', '64'])
    b.get_yticklabels()[2].set_weight('bold')
    for y, k in zip(range(3, -1, -1), cfg['budgets'], strict=True):
        for metric, marker, color, shift in [('precision', 'o', teal, .143), ('recall', 'D', ink, -.143)]:
            x = 100*m[k][metric]
            b.scatter(x, y+shift, color=color, marker=marker, s=48, zorder=4, ec='white', lw=.65)
            left = x >= 75
            b.text(x+(-2.2 if left else 2.2), y+shift, f'{x:.2f}%', fontsize=9.6,
                   va='center', ha='right' if left else 'left', color=color,
                   bbox=dict(fc='#ebf3f5' if k == 32 else 'white', ec='none', pad=.5),
                   weight='bold' if k == 32 else 'normal')
    b.set_xlabel('Precision and recall for reversal starts  (%)', fontsize=10.4, labelpad=10)
    fig.legend(handles=[Line2D([], [], marker='o', ls='', color=teal, label='Precision'),
                        Line2D([], [], marker='D', ls='', color=ink, label='Recall'),
                        Line2D([], [], ls='--', color=copper, label='90% target')],
               frameon=False, loc='center left', bbox_to_anchor=(.6, .714), ncol=3,
               fontsize=10, columnspacing=1.4, handlelength=1.45)
    fig.text(.028, .114, 'A    Each row uses its own peak as zero. Twelve of the 20 missed starts belong '
             'to the first interval. All three false alarms adjoin the second.', fontsize=10.4)
    fig.text(.028, .055, 'B    The original three-beat proxy predicted no positives. At 72 periods, '
             'all models and the full simulation gave zero positives, so recall is undefined.', color=gray, fontsize=10.3)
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
