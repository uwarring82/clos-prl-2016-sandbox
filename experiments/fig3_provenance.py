# SPDX-License-Identifier: MIT
"""Retrospective checks of the older one-ion table and the Fig. 3 solid paths.

From the repository root run python -I experiments/fig3_provenance.py AUTHOR_PDF.
Without the PDF only the local archive check runs. See the accompanying lab
note for how these fixed hypotheses were found. No parameter tuning here.
Prepared with OpenAI Codex, 2026-12-18.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy
from scipy.linalg import expm

HERE = Path(__file__).resolve()
ROOT = HERE.parents[1]
TABLE = ROOT / "numerics/params/ref/old_1ion_nums.txt"
DIGEST = "02ac4761526073b679cde6f17706f9505579451a8e356ba7a8a5aacb7ef1f7b5"
DRIVE, AXIAL = .730, .724  # MHz, ordinary frequencies
ETA = (2*np.pi / (279.65e-9/np.sqrt(2))
       * np.sqrt(1.05457173e-34/(2*25*1.66e-27*2*np.pi*AXIAL*1e6)))
FULL = .07*np.arange(201)
POST = FULL[15:]
REGULAR = np.arange(-4, 55)/20
TAIL = np.array([2.78, 2.86, 3.04])


def evolve(freq, nc, nbar, x):
    """Real oscillator quadrature, equivalent to a phase rotation of the Fock states.

    Sum probabilities to flip the spin from +1, for each initial Fock state.
    The displacement is exponentiated directly in the truncated oscillator.
    """
    d = nc + 1
    k = np.arange(d)
    a = np.diag(np.sqrt(k[1:]), 1)
    flip = DRIVE/2 * expm(ETA*(a-a.T))
    levels = AXIAL*np.diag(k)
    p = (nbar/(1+nbar))**k
    p /= p.sum()
    out = []
    for det in freq:
        bias = np.eye(d)*det/2
        h = np.block([[levels+bias, flip], [flip.T, levels-bias]])
        energy, u = np.linalg.eigh(h)
        phase = np.exp(-2j*np.pi*np.outer(x/DRIVE, energy))
        amp = (phase[:, None, :]*u[d:]) @ u[:d].T
        out.append(1-2*(np.sum(abs(amp)**2, axis=1) @ p))
    return np.array(out)


def statistics(traces, ddof=1):
    return np.column_stack((traces.mean(axis=1), traces.std(axis=1, ddof=ddof)))


def errors(pred, ref):
    if pred.shape != ref.shape or not np.isfinite(pred-ref).all():
        raise ValueError("Invalid comparison shapes or non-finite result")
    delta = pred-ref
    return {name: dict(rms=float(np.sqrt(np.mean(v**2))), max_abs=float(max(abs(v))))
            for name, v in zip(('mu', 'delta'), delta.T, strict=True)}


def compare(freq, ref, nc, nbar, grid, ddof=1):
    return dict(nc=nc, nbar=nbar, count=len(freq), samples=len(grid), ddof=ddof,
                first_x=float(grid[0]), last_x=float(grid[-1]),
                step=float(grid[1]-grid[0]),
                **errors(statistics(evolve(freq, nc, nbar, grid), ddof), ref))


def archive():
    if sha256(TABLE.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != DIGEST:
        raise ValueError("Unexpected one-ion table")
    table = np.loadtxt(TABLE)
    f, ref = table[:, 0], table[:, 1:]
    np.testing.assert_allclose(f, -.2+.08*np.arange(37), rtol=0, atol=1e-14)
    traces = evolve(f, 6, .8, FULL)
    np.testing.assert_allclose(statistics(traces), ref, rtol=0, atol=1e-10)
    cases = {f"finite_{n}": compare(f, ref, n, .8, FULL) for n in (5, 6, 7, 10, 20)}
    cases["divisor_S"] = compare(f, ref, 6, .8, FULL, 0)
    cases["drop_transient"] = compare(f, ref, 6, .8, POST)
    cases["stated_window"] = compare(f, ref, 6, .8, POST[POST <= 13])
    return cases


def solid(pdf):
    # Optional PDF dependency. The archive test runs offline with NumPy and SciPy.
    sys.path.insert(0, str(HERE.parent))
    import clos_figure_check as check
    with check.fitz.open(check.checked(pdf, check.PDF)) as doc:
        f, mu, fluct = check.fig3(doc[3].get_drawings(), 1)
    grid = np.r_[REGULAR, TAIL]
    np.testing.assert_allclose(f, grid, rtol=0, atol=.00025)
    ref = np.column_stack((mu, fluct))
    a, b = ref[:len(REGULAR)], ref[len(REGULAR):]
    cases = {
        "candidate": compare(REGULAR, a, 10, 1., POST),
        "divisor_S": compare(REGULAR, a, 10, 1., POST, 0),
        "cutoff_20": compare(REGULAR, a, 20, 1., POST),
        "occupation_08": compare(REGULAR, a, 10, .8, POST),
        "stated_window": compare(REGULAR, a, 10, 1., POST[POST <= 13]),
        "config_grid_only": compare(REGULAR, a, 10, 1., np.linspace(1, 13, 200)),
        "include_transient": compare(REGULAR, a, 10, 1., FULL),
        "drop_last": compare(REGULAR, a, 10, 1., POST[:-1]),
    }
    tail = {f"finite_{n}": compare(TAIL, b, n, .8, POST) for n in (10, 20, 30)}
    tail["unchanged_regular"] = compare(TAIL, b, 10, 1., POST)
    tail["occupation_1"] = compare(TAIL, b, 20, 1., POST)
    # Check every spin value independently using the complex energy-basis method.
    largest = 0.
    series = []
    for dets, nc, nb in [(REGULAR, 10, 1.), (TAIL, 20, .8)]:
        traces = evolve(dets, nc, nb, POST)
        check_z = np.stack([check.thermal_ed(POST, nc, DRIVE, d, nb, AXIAL)[0]
                            for d in dets])
        np.testing.assert_allclose(traces, check_z, atol=1e-10, rtol=0)
        largest = max(largest, float(np.max(abs(traces-check_z))))
        series.append(statistics(traces))
    pred = np.vstack(series)
    np.testing.assert_allclose(pred[:, 0], mu, atol=3e-5, rtol=0)
    np.testing.assert_allclose(pred[:, 1], fluct, atol=1e-5, rtol=0)
    return dict(pdf_sha256=check.PDF, pymupdf=check.fitz.__version__,
                max_frequency_error_MHz=float(max(abs(f-grid))),
                regular=cases, tail=tail, combined=errors(pred, ref),
                max_independent_spin_difference=largest,
                columns=["detuning_MHz", "mu_model", "delta_model",
                         "mu_model_minus_path", "delta_model_minus_path"],
                rows=np.column_stack((grid, pred, pred-ref)).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("author_pdf", type=Path, nargs="?")
    args = parser.parse_args()
    clock = time.perf_counter()
    report = dict(paper="https://doi.org/10.1103/PhysRevLett.117.170401",
                  issue="https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3",
                  scope="Retrospective one-ion hypotheses. Historical driver unconfirmed.",
                  started_utc=datetime.now(timezone.utc).isoformat(),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  old_table_sha256_lf=DIGEST, drive_MHz=DRIVE, axial_MHz=AXIAL, eta=ETA,
                  old_table=archive())
    if args.author_pdf is not None:
        report["author_v2"] = solid(args.author_pdf)
    report["elapsed_s"] = time.perf_counter()-clock
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
