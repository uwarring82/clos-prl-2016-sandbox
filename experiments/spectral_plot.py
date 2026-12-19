# SPDX-License-Identifier: MIT
"""Plot the change in leading beats and audit the three exceptions.

Panel B is exploratory. Ranks are specific to the indicated length.
OpenAI Codex, 2026-12-18.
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

ROOT = Path(__file__).resolve().parents[1]


def at_center(term, k, rate):
    """Cosine coefficient referred to the sample center instead of the start."""
    row = term['windows'][k]
    delta = (row['length']-1/rate)/2
    z = complex(*row['signed_coefficient'])*np.exp(-2j*np.pi*term['frequency']*delta)
    if abs(z.imag) > 1e-10:
        raise ValueError('Non-negligible sine quadrature')
    return z.real


def exceptions(case, band):
    """Keep the original SD sum in the threshold."""
    long = case['comparisons'][1]
    out = []
    for row in long['examples'][1:]:
        v = sum(row['D_B_S'])
        partial = row['D_B_S'][0]+sum(row['terms'][k] for k in long['ranking'])
        out.append((row['start'], partial, v, band*v/row['difference']))
    return np.array(out).T


def plot(path):
    run = json.loads((ROOT/'results/spectral/run.json').read_bytes())
    case = run['cases'][0]
    drive = json.loads((ROOT/'numerics/params/fig2_N1_dense.json').read_bytes())['Om']
    if (case['cutoff'], case['rate']) != (30, 64):
        raise ValueError('Check numerical settings')
    top = [case['terms'][i] for i in case['comparisons'][0]['ranking'][:3]]
    if any(t['kind'] != 'difference' or t['detuning_MHz'] != .7 for t in top):
        raise ValueError('Check leading terms')
    x, part, total, band = exceptions(case, run['settings']['tie_band_sd'])
    ink, gray = '#132f45', '#465f71'
    teal, copper = '#007883', '#bd4d21'
    plt.rcParams.update({'font.size': 11, 'text.color': ink, 'axes.labelcolor': ink,
                         'xtick.color': gray, 'ytick.color': gray, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.spines.left': False,
                         'axes.edgecolor': '#aebfca', 'axes.unicode_minus': True})
    fig = plt.figure(figsize=(13, 6.7))
    a = fig.add_axes([.103, .30, .365, .365])
    b = fig.add_axes([.617, .30, .345, .365])
    fig.text(.028, .925, 'Longer observations change which beat dominates the variance difference',
             fontsize=17, weight='bold')
    fig.text(.028, .865, 'One ion    /    Temporal variance of ⟨σ' + r'$_z$' +
             '⟩ at +0.70 MHz minus the variance at zero detuning    /    Matched sample centers',
             color=gray, fontsize=11)
    fig.text(.028, .783, 'A    Three leading beats at 12 periods', fontsize=13.2, weight='bold')
    fig.text(.553, .783, 'B    Three reversals at 48 periods', fontsize=13.2, weight='bold')
    y = np.arange(2, -1, -1)
    for axis in (a, b):
        axis.set_ylim(-.55, 2.55)
        axis.set_axisbelow(True)
        axis.grid(axis='x', color='#e3ebee')
        axis.axvline(0, color=gray, lw=1.1)
        axis.tick_params(axis='y', length=0, pad=9)
    for k, (color, dy) in enumerate([(teal, .155), (copper, -.155)]):
        values = [1e3*at_center(t, k, case['rate']) for t in top]
        bars = a.barh(y+dy, values, height=.245, color=color,
                      label=f"{case['comparisons'][k]['length']} periods")
        a.bar_label(bars, labels=[f'{v:+.2f}'.replace('-', '−') for v in values],
                    padding=5, color=color, size=10, weight='bold')
    a.set_yticks(y, [f"{abs(t['frequency'])*drive*1000:.2f} kHz" for t in top])
    a.set(xlim=(-10, 40), xticks=[-10, 0, 10, 20, 30, 40])
    a.set_xlabel('Signed coefficient at the sample center (×10⁻³)', labelpad=9)
    a.legend(loc='lower left', bbox_to_anchor=(-.025, 1.01), ncol=2, frameon=False,
             fontsize=10.4, handlelength=1.4)
    part, total, band = [1e3*v for v in (part, total, band)]
    b.hlines(y, part, total, color='#afc0c8', lw=2.5)
    b.scatter(part, y, marker='o', fc='white', ec=teal, linewidth=2, s=76,
              label='D + top five', zorder=4)
    b.scatter(total, y, s=85, fc=copper, ec='white', linewidth=.8, label='All terms', zorder=4)
    b.vlines(band, y-.16, y+.16, lw=2, color=ink, label='Reversal boundary', zorder=3)
    for start, stop, yy in zip(part, total, y, strict=True):
        for v, color in [(start, teal), (stop, copper)]:
            b.text(v, yy+.19, f'{v:+.2f}'.replace('-', '−'), color=color, weight='bold',
                   ha='center', fontsize=10)
    b.set_yticks(y, [f'x = {s:,.0f}' for s in x])
    b.set(xlim=(-4.05, 2.18), xticks=np.arange(-4, 3))
    b.set_xlabel('Difference in sample variance (×10⁻³)', labelpad=9)
    b.legend(loc='lower left', bbox_to_anchor=(-.09, 1.01), ncol=3, frameon=False,
             fontsize=10, handlelength=1.2, columnspacing=1.2)
    fig.text(.028, .13, 'A    The 28.84 kHz coefficient changes sign. The slower 12.08 kHz beat '
             'has the largest amplitude at 48 bare Rabi periods.', fontsize=10.6)
    fig.text(.028, .071, 'B    At each start x, the constant term D plus the five largest 48-period '
             'terms stays negative. The boundary uses the observed SD sum × 0.001.',
             color=gray, fontsize=10.2)
    fig.savefig(path, facecolor='white', dpi=165)
    plt.close(fig)
    subprocess.run([sys.executable, '-I', ROOT/'tools/strip_png_text.py', path], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.output.exists() or args.output.suffix.lower() != '.png':
        parser.error('Choose an unused .png path')
    plot(args.output)
