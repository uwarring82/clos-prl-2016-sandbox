# SPDX-License-Identifier: MIT
"""Post-hoc spectator diagnostic. Run with python -I bench/methods/spectator_control.py.

Replay the two independent phase streams from run.py on a smaller model
with eta_5 = 0. Both estimators now have the same expectation, regardless
of the spectator window. Any discrepancy comes from finite sampling.
This control cannot bound the window bias at the physical eta_5.
"""
import json
import sys
from functools import reduce
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from propagators import SpinModes, _uniform, thermal_weights  # noqa: E402

SOURCE = "1b385f00dab8"
CUTS = [3, 6, 6, 6]
GRID, FULL_SEED, HYBRID_SEED = 30, 7, 3  # from run.py, run_n and n5


def read(name):
    return json.loads((HERE / "results" / name).read_text())


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def saved_stats(t, full, hybrid):
    """Descriptive only. Saved hybrid SE pools columns sharing an occupation."""
    delta = np.subtract(full["sz"], hybrid["sz"])
    se = np.hypot(full["se"], hybrid["se"])
    use = t > 0
    z = delta[use] / se[use]
    k = np.argmax(abs(delta[use]))
    j = np.argmax(abs(z))
    return dict(t0_difference=float(delta[0]), t0_combined_se=float(se[0]),
                nominal_z_rms_including_t0=rms(delta / se) if se[0] > 0 else None,
                nominal_z_rms_positive_t=rms(z), max_abs_z=float(abs(z[j])),
                max_abs_z_period=float(t[use][j]), peak_abs_difference=float(abs(delta[use][k])),
                peak_period=float(t[use][k]), peak_combined_se=float(se[use][k]),
                peak_abs_z=float(abs(z[k])))


def phase_columns(model, nbar, full, hybrid):
    """Return weighted spin-up amplitudes with the uncoupled fifth mode traced out."""
    q = tuple(c + 1 for c in full["cutoffs"])
    occ = np.indices(model.q).reshape(4, -1)
    amp = np.sqrt(thermal_weights(nbar[:4], model.q))[:, None]

    # The full random state splits into incoherent n5 sectors after tracing mode 5.
    r = full["R"]
    key = np.ravel_multi_index(occ, (GRID,) * 4).astype(np.uint64) * GRID
    full_cols = []
    for n, weight in enumerate(thermal_weights(nbar[4:], q[4:])):
        ids = (key + n)[:, None] * r + np.arange(r, dtype=np.uint64)
        phi = _uniform(ids, FULL_SEED)
        full_cols.append(amp * np.sqrt(weight / r) * np.exp(2j * np.pi * phi))

    # Replay even the unused RNG positions from each original spectator window.
    # Otherwise reducing the active cutoffs would silently change the phases.
    r, s, w = hybrid["R"], hybrid["S"], hybrid["window"]
    rng = np.random.default_rng(HYBRID_SEED)
    draws = rng.geometric(1 - nbar[4] / (1 + nbar[4]), size=s) - 1
    idx = np.ravel_multi_index(occ, q[:4])
    hybrid_cols = []
    for i, n in enumerate(draws):
        offset = min(n, w)
        width = offset + w + 1
        gen = np.random.default_rng(HYBRID_SEED * 1000 + i)
        phi = gen.random((np.prod(q[:4]) * width, r))[idx * width + offset]
        hybrid_cols.append(amp * np.exp(2j * np.pi * phi) / np.sqrt(r * s))
    return np.hstack(full_cols), np.hstack(hybrid_cols), draws


def control_trace(model, a, b, times):
    """Dense ED on four active modes. The signed density has trace zero."""
    d = model.d
    h = np.diag(np.tile(model.E0, 2))
    h[:d, d:] = (model.Om / 2) * reduce(np.kron, model.D)
    h[d:, :d] = h[:d, d:].T
    energies, vectors = eigh(h, overwrite_a=True)
    up = vectors[:d]
    np.testing.assert_allclose([np.vdot(c, c).real for c in (a, b)], 1, atol=1e-12, rtol=0)
    # sigma_z = 2 P_up - I, and the identity cancels in the difference.
    x = up.T @ np.hstack([a, b])
    sign = np.r_[np.ones(a.shape[1]), -np.ones(b.shape[1])]
    coeff = (x * sign) @ x.conj().T
    coeff *= up.T @ up
    phase = np.exp(-2j * np.pi * np.outer(energies, times))
    signal = 2 * np.sum(phase * (coeff @ phase.conj()), axis=0)
    np.testing.assert_allclose(signal.imag, 0, atol=1e-11)
    return signal.real


def main():
    n4, n5 = read("n4.json"), read("n5.json")
    h4 = read("n4_hybrid.json")
    t = np.asarray(n5["periods"])
    if n4["periods"] != h4["periods"] or h4["periods"] != t.tolist() or t[0] != 0:
        raise ValueError("Expected the same time grid starting at zero")
    p = n5["parameters"]
    f5 = n5["runs"]["typical_converged"]
    h5 = n5["runs"]["hybrid_spectator_mode5"]
    model = SpinModes(p["omega"][:4], p["eta"][:4], p["Om"], CUTS)
    a, b, draws = phase_columns(model, p["nbar"], f5, h5)
    null = control_trace(model, a, b, t / p["Om"])
    delta = np.subtract(f5["sz"], h5["sz"])
    use = t > 0
    j = np.argmax(np.abs(delta))
    out = dict(source_commit=SOURCE, source_files=["n4.json", "n4_hybrid.json", "n5.json"],
               sign="full minus hybrid", positive_times=int(use.sum()),
               saved_n4=saved_stats(t, n4["runs"]["typical_converged"], h4),
               saved_n5=saved_stats(t, f5, h5),
               post_hoc_n5_control=dict(active_cutoffs=CUTS, eta5=0, full_seed=FULL_SEED,
                   full_R=f5["R"], phase_grid=GRID, hybrid_seed=HYBRID_SEED,
                   hybrid_R=h5["R"], hybrid_S=h5["S"], window=h5["window"],
                   spectator_draws=draws.tolist(), saved_peak_period=float(t[j]),
                   saved_at_peak=float(delta[j]), control_at_peak=float(null[j]),
                   control_trace=null.tolist(),
                   correlation=float(np.corrcoef(delta[use], null[use])[0, 1]),
                   rms_saved=rms(delta[use]), rms_control=rms(null[use]),
                   rms_saved_minus_control=rms((delta - null)[use])))
    print(json.dumps(out, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
