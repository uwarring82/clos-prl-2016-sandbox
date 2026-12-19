# SPDX-License-Identifier: MIT
"""Fixed two- to four-ion Fig. 3 hypotheses. See notes/2026-12-18-fig3.md.

Run with OPENBLAS_NUM_THREADS=1 python -I experiments/fig3_modes.py AUTHOR_PDF.
Without the PDF the program tests only the old tables. Dense diagonalization
can take several minutes. Prepared with OpenAI Codex, 2026-12-18.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import expm

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from fig3_provenance import FULL, REGULAR, ROOT, errors, statistics

HASHES = {
    2: "93f02d450e305765b9d37dfb7c09d5547f281eebd1aaade1383822155b4bceab",
    3: "d9910c7d59bfdd1e7912fb29ec533eb7f1180c9ba6e35cc0e07fdbfc3b3e0894",
}
AXIAL = .707
ETA = (2*np.pi*np.sqrt(2)/279.65e-9
       * np.sqrt(1.05457173e-34/(2*25*1.66e-27*2*np.pi*AXIAL*1e6)))
# Drive in MHz, mean occupations, squared frequency ratios, inverse squared
# mode amplitudes for an end ion, cutoff for the last two detunings.
SETTINGS = {
    2: (.95, [.3, 1.], [1, 3], [2, 2], 20),
    3: (1.28, [.6, 1.1, .9], [1, 3, 29/5], [3, 2, 6], 9),
}
EXTRA = np.array([2.78, 2.86])


def traces(n, c, freq):
    """Thermal spin signal from energy gaps, with finite mode displacements."""
    drive, nb, factors, amplitudes, _ = SETTINGS[n]
    return calculate(c, freq, AXIAL, drive, nb, np.sqrt(factors), 1/np.sqrt(amplitudes))


def calculate(c, freq, axial, drive, nb, ratios, amplitudes):
    etas = ETA*np.sqrt(AXIAL/axial)*amplitudes/np.sqrt(ratios)
    k = np.arange(c+1)
    a = np.diag(np.sqrt(k[1:]), 1)
    flip = np.array([[drive/2]])
    levels = np.zeros(1)
    weights = np.ones(1)
    for eta, r, b in zip(etas, ratios, nb, strict=True):
        flip = np.kron(flip, expm(eta*(a-a.T)))
        levels = (levels[:, None]+axial*r*k).ravel()
        weights = np.kron(weights, (b/(1+b))**k)
    weights /= weights.sum()
    out = []
    for det in freq:
        # A constant energy offset puts the entire bias in the up block.
        h = np.block([[np.diag(levels+det), flip],
                      [flip.T, np.diag(levels)]])
        energy, u = np.linalg.eigh(h)
        up = u[:len(levels)]
        rho = up.T @ (weights[:, None]*up)
        z = 2*(up.T @ up)-np.eye(len(energy))
        phase = np.exp(-2j*np.pi*np.outer(FULL/drive, energy))
        signal = ((phase @ (rho*z))*phase.conj()).sum(axis=1).real
        np.testing.assert_allclose(signal[0], 1, atol=1e-10, rtol=0)
        out.append(signal)
    return np.array(out)


def archive(n):
    path = ROOT / f"numerics/params/ref/old_{n}ion_nums.txt"
    if sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != HASHES[n]:
        raise ValueError(f"Unexpected table for N={n}")
    table = np.loadtxt(path)
    f, ref = table[:, 0], table[:, 1:]
    np.testing.assert_allclose(f, -.2+.08*np.arange(37), rtol=0, atol=1e-14)
    y = traces(n, 6, f)
    pred = statistics(y)
    np.testing.assert_allclose(pred, ref, rtol=0, atol=1e-9)
    return dict(sha256_lf=HASHES[n], nc=6, samples=len(FULL), count=len(f),
                full=errors(pred, ref), drop_transient=errors(statistics(y[:, 15:]), ref))


def solid(n, drawings):
    from clos_figure_check import fig3
    f, mu, fluct = fig3(drawings, n)
    grid = np.r_[REGULAR, EXTRA]
    np.testing.assert_allclose(f, grid, rtol=0, atol=.00025)
    ref = np.column_stack((mu, fluct))
    a, b = ref[:len(REGULAR)], ref[len(REGULAR):]
    nc = SETTINGS[n][-1]
    y = traces(n, 7, grid)
    first, last = y[:len(a)], y[len(a):]
    main = statistics(first[:, 15:])
    tail = statistics(traces(n, nc, EXTRA)[:, 15:])
    pred = np.vstack((main, tail))
    np.testing.assert_allclose(pred[:, 0], mu, atol=4e-5, rtol=0)
    np.testing.assert_allclose(pred[:, 1], fluct, atol=1e-5, rtol=0)
    # The control at the larger cutoff is costly. Use the same three
    # detunings for both series instead of inferring the cutoff from the tail.
    subset = [0, 4, 12]
    control = statistics(traces(n, nc, REGULAR[subset])[:, 15:])
    return dict(max_frequency_error_MHz=float(max(abs(f-grid))),
                regular=dict(nc=7, count=len(a), **errors(main, a)),
                tail=dict(nc=nc, count=len(b), **errors(tail, b)),
                combined=errors(pred, ref), samples=len(FULL)-15,
                regular_including_transient=errors(statistics(first), a),
                regular_through_13=errors(statistics(first[:, (FULL >= 1) & (FULL <= 13)]), a),
                tail_with_nc7=errors(statistics(last[:, 15:]), b),
                cutoff_control=dict(detuning_MHz=REGULAR[subset].tolist(),
                                    seven=errors(main[subset], a[subset]),
                                    larger=errors(control, a[subset])),
                columns=["detuning_MHz", "mu_model", "delta_model",
                         "mu_model_minus_path", "delta_model_minus_path"],
                rows=np.column_stack((grid, pred, pred-ref)).tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("author_pdf", type=Path, nargs="?")
    args = parser.parse_args()
    clock = time.perf_counter()
    report = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  axial_MHz=AXIAL, eta_single=ETA, ddof=1,
                  x_grid="0.07*j, j=0..200 (archive) or 15..200 (solid candidate)")
    if args.author_pdf is not None:
        from clos_figure_check import PDF, checked, fitz
        with fitz.open(checked(args.author_pdf, PDF)) as doc:
            drawings = doc[3].get_drawings()
        report["pdf_sha256"] = PDF
    for n, (drive, nb, ratios, amps, _) in SETTINGS.items():
        row = dict(drive_MHz=drive, nbar=nb, squared_ratios=ratios,
                   inverse_squared_amplitudes=amps, old_table=archive(n))
        if args.author_pdf is not None:
            row["author_v2"] = solid(n, drawings)
        report[f"N{n}"] = row
    report["elapsed_s"] = time.perf_counter()-clock
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
