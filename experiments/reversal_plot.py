# SPDX-License-Identifier: MIT
"""Plot the retrospective three-beat substitutions. OpenAI Codex, 2026-12-18."""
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
    record = json.loads((ROOT/'results/reversal/run.json').read_bytes())
    case = record['cases'][0]
    row = case['lengths'][0]
    intervals, detail = row['intervals'], row['detail']
    band = 1000*record['settings']['band']
    alarms = row['models']['restore_plus']['alarms']
    if ((case['cutoff'], case['rate'], row['length'], len(intervals), band) != (30, 64, 60, 7, 1)
            or len(alarms) != 2 or alarms[0]['hits'] or alarms[1]['hits'] != 41
            or row['bounds']['proxy']['triangle_upper'] >= 0):
        raise ValueError('Recheck annotation and axis limits')
    ink, gray = '#132f45', '#496175'
    styles = [('full', 'Full dynamics', '#007883', 'o', '-'),
              ('proxy', 'Three beats', ink, 's', (0, (5, 2))),
              ('restore_plus', 'Restore +0.70 MHz only', '#c34a13', '^', '-'),
              ('restore_zero', 'Restore resonance only', '#7762ac', 'D', (0, (2, 1.5)))]
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(13.45, 7.3))
    a = fig.add_axes([.076, .251, .462, .465])
    b = fig.add_axes([.602, .251, .37, .465])
    fig.text(.028, .925, 'Three beats miss all seven reversal intervals at 60 Rabi periods',
             fontsize=17.4, weight='bold')
    fig.text(.028, .866, 'One ion    /    The shaded region marks a reversal. The temporal spin SD at '
             '+0.70 MHz exceeds the resonant SD by more than 0.001.', color=gray, fontsize=11)
    fig.text(.028, .77, 'A    First three intervals', fontsize=13.7, weight='bold')
    fig.text(.568, .77, 'B    At the peak of each interval', fontsize=13.7, weight='bold')
    for axis in (a, b):
        axis.set_axisbelow(True)
        axis.set_ylim(-6.48, 4.2)
        axis.set_yticks([-6, -4, -2, 0, 1, 2, 4])
        axis.axhspan(band, 4.2, color='#e0f2ec', zorder=0)
        axis.axhline(band, color='#548878', lw=1.1)
        axis.grid(axis='y', color='#d5dfe6', lw=.68)
        axis.tick_params(axis='y', length=0, pad=5)
    keys = np.arange(7)
    handles = []
    for k, (name, label, color, marker, ls) in enumerate(styles):
        y = 1000*np.array(detail['curves'][name])
        x = detail['first']+detail['step']*np.arange(len(y))
        a.plot(x, y, color=color, lw=2.15 if name == 'full' else 1.74, ls=ls)
        b.scatter(keys+.105*(k-1.5), [1000*r['peak'][name] for r in intervals],
                  s=58, marker=marker, c=color, edgecolor='white', lw=.8, zorder=3)
        handles.append(Line2D([], [], color=color, lw=1.9, ls=ls, marker=marker, label=label))
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(.5, .82), ncol=4,
               frameon=False, handlelength=2.7, columnspacing=2.8, fontsize=10.4)
    a.set(xlim=(x[0], x[-1]), xticks=np.arange(119.5, 123.1, .5))
    a.set_xlabel('Window start in bare Rabi periods', labelpad=10)
    a.set_ylabel('SD difference  (×10⁻³)', labelpad=8)
    a.annotate('False alarm', xy=(121.83, 1.43), xytext=(121.43, 3.09), fontsize=10,
               color=styles[2][2], arrowprops=dict(arrowstyle='->', color=styles[2][2]))
    b.set(xlim=(-.48, 6.48))
    b.set_xticks(keys, [f"{r['peak_start']:.2f}" for r in intervals], fontsize=9.4)
    b.set_xlabel('Start at peak in Rabi periods (categorical axis)', labelpad=10, fontsize=10)
    fig.text(.028, .106, 'A    Restoring only the +0.70 MHz trace recovers 41 starts near period 122.75. '
             'It also gives 50 false alarms, 49 of them in one earlier interval.', fontsize=10.55)
    fig.text(.028, .051, 'B    All four values in a group use the same start. The scan shifts starts by '
             '1/128 period and samples 64 times per period within each window.', fontsize=10.35, color=gray)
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
