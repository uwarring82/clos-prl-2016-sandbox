# SPDX-License-Identifier: MIT
"""Independent checks of the scored low-signal benchmark.

rescore  Rebuild every frozen check from the stored part files with NumPy alone.
replay   Regenerate one four-ion batch from the seed rule, propagate it by explicit
         spectral evolution, and recompute the cross-draw variances, the synthetic
         controls, the delete-one jackknife and the integrated overlap Y from their
         written definitions, with explicit loops over draws.
"""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import eigh
from scipy.stats import t as student

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "experiments/fig4time"), str(ROOT / "bench/methods")]
import fig4_ed as ed

OUT = ROOT / "results/low_signal/calibration"
KHZ = (57, 257, 457, 657, 857)
STARTS = (9, 21, 33, 37, 41, 45)
T95 = float(student.ppf(0.975, 15))
REPLAY = (4, 657, 6)


def rows(n, d):
    out = []
    for part in range(10):
        out += json.loads((OUT / f"n{n}_{d}" / f"part{part:02}.json").read_bytes())["spin"]
    return out


def rescore():
    saved = json.loads((OUT / "score.json").read_bytes())
    report, worst = {}, 0.0
    for n, keys in ((4, ("physical/D21", "physical/D45", "physical/V45", "weak/D45", "weak/V45", "zero/V45")),
                    (2, ("null/D21", "null/D45"))):
        data = {d: rows(n, d) for d in KHZ}
        for key in keys:
            hit = fall = rise = total = 0
            for d in KHZ:
                for row in data[d]:
                    y, v, se, _ = row[key]
                    lo, hi = v - T95 * se, v + T95 * se
                    hit += lo <= y <= hi
                    fall += hi < 0
                    rise += lo > 0
                    total += 1
            mine = dict(coverage=hit / total, upper_negative=fall / total, lower_positive=rise / total)
            theirs = saved["spin"][str(n)]["pooled"][key]
            worst = max(worst, abs(mine["coverage"] - theirs["coverage"]["fraction"]),
                        abs(mine["upper_negative"] - theirs["upper_negative"]["fraction"]),
                        abs(mine["lower_positive"] - theirs["lower_positive"]["fraction"]))
            report[f"n{n}/{key}"] = dict(batches=total, **mine)
    for cell in ("n2_700", "n3_700"):
        values, exact = [], None
        for part in range(10):
            obj = json.loads((OUT / cell / f"part{part:02}.json").read_bytes())
            values += obj["purity"]
            exact = obj["exact"]
        y40 = np.array(values)[:, 3, :16]
        mean, half = y40.mean(1), T95 * y40.std(1, ddof=1) / 4
        mine = {k: float(np.mean((mean - half <= exact[k][0]) & (exact[k][0] <= mean + half)))
                for k in ("40", "continuous")}
        mine["inverse_relative_bias"] = float(np.mean(1 / mean) * exact["continuous"][0] - 1)
        theirs = saved["purity"][cell]["results"]["Y40"]["16"]
        worst = max(worst, abs(mine["40"] - theirs["student"]["grid"]["coverage"]),
                    abs(mine["continuous"] - theirs["student"]["continuous"]["coverage"]),
                    abs(mine["inverse_relative_bias"] - theirs["continuous"]["inverse_relative_bias"]))
        report[cell] = mine
    if worst > 1e-12:
        raise ValueError(f"Score replay differs by {worst}")
    return dict(max_abs_difference=worst, values=report)


def variance(paths):
    """All ordered pairs of distinct draws. paths has shape (draws, times)."""
    c = paths - paths.mean(axis=1, keepdims=True)
    m, length = c.shape
    total = 0.0
    for r in range(m):
        for s in range(m):
            if r != s:
                total += c[r] @ c[s]
    return total / (m * (m - 1) * (length - 1))


def jackknife(stat, paths):
    """paths maps a window to (draws, times). Delete the same draw everywhere."""
    m = len(next(iter(paths.values())))
    deleted = np.array([stat({a: np.delete(x, r, axis=0) for a, x in paths.items()}) for r in range(m)])
    return float(np.sqrt((m - 1) / m * np.sum((deleted - deleted.mean()) ** 2)))


def replay(n=REPLAY[0], khz=REPLAY[1], nc=REPLAY[2]):
    axial, drive, nbar = ed.TABLE3[n]
    ratio, b = ed.modes(n)
    omega = axial * ratio
    eta = 0.54 * b * np.sqrt(omega[0] / omega)
    energy, vec = eigh(ed.hamiltonian(nc, omega, eta, drive, khz / 1000))
    w = np.ones(1)
    for mean in nbar:
        w = np.kron(w, (mean / (1 + mean)) ** np.arange(nc + 1) / (1 + mean))
    half = len(w)
    rng = np.random.Generator(np.random.PCG64([20261221, n, khz, 0, 0]))
    u = np.exp(2j * np.pi * rng.random((16, *[nc + 1] * n))).reshape(16, half)
    amp = (np.sqrt(w) * u) @ vec[:half]                       # draws x eigenstates
    saved = json.loads((OUT / f"n{n}_{khz}" / "part00.json").read_bytes())
    truth_trace = np.array(json.loads((ROOT / "results/relax/runs" / f"n{n}_{khz}.json").read_bytes())
                           ["boxes"]["high"]["trace"])

    def spin_at(periods):
        phase = np.exp(-2j * np.pi * np.outer(periods / drive, energy))
        out = np.empty((16, len(periods)))
        for r in range(16):
            psi = (phase * amp[r]) @ vec.T                     # times x basis
            out[r] = 2 * np.sum(np.abs(psi[:, :half]) ** 2, axis=1) - w.sum()
        return out

    paths, exact = {}, {}
    for a in STARTS:
        paths[a] = spin_at(a + np.arange(81) / 20)
        exact[a] = truth_trace[(a - 1) * 40 : (a + 3) * 40 + 1 : 2]
    worst = 0.0

    def compare(label, series, target):
        nonlocal worst
        for a in STARTS:
            if a == 9 and label != "physical":
                continue
            checks = [(f"{label}/V{a}", lambda p, a=a: variance(p[a]), target[a])]
            if a != 9:
                checks.append((f"{label}/D{a}", lambda p, a=a: variance(p[a]) - variance(p[9]), target[a] - target[9]))
            for key, stat, y in checks:
                mine = np.array([y, stat(series), jackknife(stat, series)])
                theirs = np.array(saved["spin"][0][key][:3])
                worst = max(worst, float(np.max(np.abs(mine - theirs))))

    truth = {a: exact[a].var(ddof=1) for a in STARTS}
    compare("physical", paths, truth)
    for label, sd in (("weak", 0.03), ("zero", 0.0)):
        series, target = {9: paths[9]}, {9: truth[9]}
        for a in STARTS[1:]:
            centred = exact[a] - exact[a].mean()
            series[a] = paths[a] - exact[a] + centred * sd / np.sqrt(truth[a])
            target[a] = sd**2
        compare(label, series, target)
    lags = np.arange(481) / 40
    phase = np.exp(-2j * np.pi * np.outer(lags / drive, energy))
    y40 = np.empty(16)
    for r in range(16):
        psi = (phase * amp[r]) @ vec.T
        overlap = np.abs(psi[:, :half]) ** 2 @ w
        y40[r] = simpson(2 * (1 - lags / 12) * overlap, dx=1 / 480)
    purity = float(np.max(np.abs(y40 / np.array(saved["purity"][0][3]) - 1)))
    return dict(cell=[n, khz], batch=0, spin_max_abs=worst, y40_max_rel=purity)


if __name__ == "__main__":
    result = dict(rescore=rescore(), replay=replay())
    if result["replay"]["spin_max_abs"] > 1e-10 or result["replay"]["y40_max_rel"] > 1e-9:
        raise SystemExit(f"Independent replay outside tolerance: {result['replay']}")
    print(json.dumps(result, indent=1, allow_nan=False))
