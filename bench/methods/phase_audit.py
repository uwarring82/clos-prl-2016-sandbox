# SPDX-License-Identifier: MIT
"""Whole-trajectory checks of thermal typicality against the cap-96 MPS.

OPENBLAS_NUM_THREADS=1 python -I bench/methods/phase_audit.py OUT.json [OUT.png]
See phase_protocol.md for the post-hoc choices and CAP96.md for the input paths.
"""
import json
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

RESULTS = Path(__file__).resolve().parent / "results"
CASES = [(4, 7), (5, 7), (5, 8)]
DRAWS = 100_000


def load_case(n, seed):
    source = RESULTS / f"n{n}.json"
    record = json.loads(source.read_text())
    source_hash = sha256(source.read_bytes()).hexdigest()
    ref = record["runs"]["typical_converged"]
    phases = json.loads((RESULTS / "phases" / f"n{n}_s{seed}.json").read_text())
    times = np.asarray(record["periods"])
    np.testing.assert_array_equal(times, np.linspace(0, 13, 131))
    r = ref["R"]
    y = np.asarray(phases["sz_time_by_column"])
    if (phases["source_sha256"] != source_hash or phases["periods"] != record["periods"]
            or phases["cutoffs"] != ref["cutoffs"] or phases["R"] != r
            or phases["ions"] != n or phases["seed"] != seed or phases["grid"] != [30]*n
            or y.shape != (times.size, r) or not np.isfinite(y).all()
            or np.max(abs(y)) > 1 + 1e-8 or not 0 <= phases["max_norm2_drift"] < 1e-8):
        raise ValueError("Phase record or source mismatch")
    np.testing.assert_allclose(y[0], 1, rtol=0, atol=1e-10)
    checks = {}
    if seed == 7:
        for key, value in [("sz", y.mean(1)), ("se", y.std(1, ddof=1) / np.sqrt(r))]:
            np.testing.assert_allclose(value, ref[key], rtol=0, atol=1e-10)
            checks[key] = float(np.max(abs(value - ref[key])))
    curves = []
    for cap in (64, 96):
        directory = RESULTS / "mps" / ("phase-audit" if cap == 96 else "")
        mps = json.loads((directory / f"n{n}_{cap}_2.json").read_text())
        if (mps["source_sha256"] != source_hash or mps["reference"] != "typical_converged"
                or mps["cutoffs"] != ref["cutoffs"] or mps["substeps"] != 2
                or mps["cap_per_spin"] != cap or mps["N"] != n):
            raise ValueError("MPS record mismatch")
        z = np.asarray(mps["sz"])
        if z.shape != times.shape or not np.isfinite(z).all():
            raise ValueError("Bad MPS trace")
        curves.append(z)
    return times, y, *curves, checks


def resample(centered, counts):
    """Rows of counts weight whole trajectories identically at every time."""
    r = centered.shape[1]
    means = counts @ centered.T / r
    # Compute the replicate SE about its own mean. Centering first avoids
    # subtracting nearly equal numbers for times near zero.
    variances = (counts @ (centered**2).T / r - means**2) / (r - 1)
    if np.any(variances <= 0):
        raise ValueError("Degenerate bootstrap draw")
    return means, np.sqrt(variances)


def bootstrap(y, delta, rng_seed, draws=DRAWS):
    """Use only t>0. Fractions are descriptive resampling frequencies."""
    r = y.shape[1]
    se = y.std(1, ddof=1) / np.sqrt(r)
    if np.any(se <= 0):
        raise ValueError("Exclude deterministic times before resampling")
    centered = y - y.mean(1, keepdims=True)
    observed = [abs(delta).max(), np.sqrt(np.mean(delta**2)), abs(delta / se).max()]
    rng = np.random.Generator(np.random.PCG64(rng_seed))
    stats = np.empty((draws, 4))
    for start in range(0, draws, 1000):
        block = stats[start:start + 1000]
        size = len(block)
        indices = rng.integers(r, size=(size, r))
        flat = (indices + r * np.arange(size)[:, None]).ravel()
        counts = np.bincount(flat, minlength=size*r).reshape(size, r)
        means, replicate_se = resample(centered, counts)
        scaled = means * np.sqrt(r / (r - 1))
        block[:, 0] = abs(scaled).max(1)
        block[:, 1] = np.sqrt((scaled**2).mean(1))
        block[:, 2] = abs(scaled / se).max(1)
        block[:, 3] = abs(means / replicate_se).max(1)
    metrics = {}
    for name, value, sample in zip(("max_abs", "rms", "max_fixed_se", "max_bootstrap_t"),
                                   observed + [observed[-1]], stats.T):
        count = int((sample >= value).sum())
        metrics[name] = dict(observed=float(value), q95=float(np.quantile(sample, .95)),
                             at_least_observed=count, fraction=count / draws)
    return dict(draws=draws, pcg64_seed=rng_seed, metrics=metrics)


def analyze(n, seed, draws=DRAWS):
    t, y, z64, z96, checks = load_case(n, seed)
    r = y.shape[1]
    mean = y.mean(1)
    delta = z96 - mean
    se = y.std(1, ddof=1) / np.sqrt(r)
    pos = t > 0
    late = (t >= 5) & (t <= 13)
    per_column = y[late].mean(0)

    def point(i):
        return dict(periods=round(float(t[i]), 10), mps96=float(z96[i]),
                    typical=float(mean[i]), delta=float(delta[i]), se=float(se[i]),
                    delta_over_se=float(delta[i] / se[i]), cap_change=float(z96[i] - z64[i]))

    summary = dict(ions=n, seed=seed, R=r, archive_max_abs_errors=checks or None,
                   peak=point(1 + abs(delta[pos]).argmax()),
                   peak_in_se=point(1 + abs(delta[pos] / se[pos]).argmax()),
                   late_mean=dict(points=int(late.sum()), typical=float(per_column.mean()),
                                  mps96=float(z96[late].mean()), delta=float(delta[late].mean()),
                                  se=float(per_column.std(ddof=1) / np.sqrt(r))),
                   bootstrap=bootstrap(y[pos], delta[pos], 20161219 + 100*n + seed, draws))
    if n == 5:
        summary["at_6p7"] = point(67)
    return summary


def plot(rows, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator
    plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#becbd2", "font.size": 10,
                         "axes.labelcolor": "#253742", "text.color": "#1e3442",
                         "xtick.color": "#465f6a", "ytick.color": "#465f6a"})
    fig, axes = plt.subplots(3, 1, figsize=(9.4, 7.5), sharex=True, sharey=True)
    fig.subplots_adjust(left=.11, right=.97, top=.825, bottom=.095, hspace=.45)
    fig.text(.11, .945, "How much does the spin discrepancy change with the phases?",
             weight="bold", size=15)
    fig.text(.11, .907, "Cap-96 MPS minus the mean of the random-phase trajectories",
             size=11)
    for ax, row in zip(axes, rows):
        n, seed, r = row["ions"], row["seed"], row["R"]
        t, y, z64, z96, _ = load_case(n, seed)
        delta = z96 - y.mean(1)
        se = y.std(1, ddof=1) / np.sqrt(r)
        se[0] = 0
        q = row["bootstrap"]["metrics"]["max_abs"]["q95"]
        ax.axhline(q, ls="--", color="#647989", lw=1.1, label="95th percentile of the absolute peak (±)")
        ax.axhline(-q, ls="--", color="#647989", lw=1.1)
        ax.fill_between(t, -se, se, color="#dcecf2", lw=0, label="±1 pointwise sampling SE")
        ax.axhline(0, color="#9ab2c0", lw=.7)
        ax.plot(t, delta, color="#154f77", lw=1.8, label="Difference")
        label = "original phases" if seed == 7 else "fresh phases"
        ax.set_title(f"{n} ions   /   {label}, seed {seed}   /   {r} trajectories",
                     loc="left", size=10, weight="bold")
        if n == 5:
            ax.axvline(6.7, color="#ad5928", alpha=.55, lw=1)
            ax.scatter(6.7, delta[67], color="#ad5928", zorder=5, s=22)
            ax.annotate(f"{delta[67]:+.4f} at 6.7", (6.7, delta[67]),
                        xytext=(12, -6 if seed == 7 else 3), textcoords="offset points", color="#98451a", size=9)
        ax.grid(axis="x", lw=.5, color="#e2e8eb")
        ax.set(xlim=(0, 13), ylim=(-.053, .053), ylabel="Δ⟨σz⟩")
        ax.xaxis.set_major_locator(MultipleLocator(1))
        ax.yaxis.set_major_locator(MultipleLocator(.02))
    axes[-1].set_xlabel("Time (bare Rabi periods)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="upper left", bbox_to_anchor=(.1, .895),
               ncol=3, frameon=False, fontsize=9)
    fig.savefig(path, dpi=160, metadata={"Software": None})
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    rows = [analyze(*case) for case in CASES]
    Path(sys.argv[1]).write_text(json.dumps(rows, indent=1, allow_nan=False) + "\n")
    if len(sys.argv) == 3:
        plot(rows, sys.argv[2])
