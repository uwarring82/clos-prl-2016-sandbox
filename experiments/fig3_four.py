# SPDX-License-Identifier: MIT
"""Four-ion Fig. 3 sampling check. Pass the pinned author PDF as argument.

OPENBLAS_NUM_THREADS=1 python -I experiments/fig3_four.py AUTHOR_PDF
Dense diagonalization of 32 Hamiltonians of dimension 2592.
Prepared with OpenAI Codex, 2026-12-18.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from clos_figure_check import PDF, anchors, axis, checked, fitz
from fig3_modes import EXTRA, ROOT, calculate, errors, statistics

CHAIN = "5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("author_pdf", type=Path)
    pdf = parser.parse_args().author_pdf
    started = datetime.now(timezone.utc).isoformat()
    clock = time.perf_counter()
    checked(ROOT / "numerics/chain.py", CHAIN)
    sys.path.insert(0, str(ROOT / "numerics"))
    from chain import modes
    with fitz.open(checked(pdf, PDF)) as doc:
        page = doc[3].get_drawings()
    axial, drive, nb, cutoff = .708, 1.37, [.7, 1., 1., 1.], 5
    x, y = anchors(page[424])
    x2, s = anchors(page[886])
    grid = np.r_[np.arange(-2, 28)/10, EXTRA]
    freq = axis(page[431], 0, range(5))(x)*axial
    np.testing.assert_allclose(x, x2, atol=.01, rtol=0)
    np.testing.assert_allclose(freq, grid, atol=.00025, rtol=0)
    mu = axis(page[432], 1, [-.3, 0, .3, .6])(y)
    sd = axis(page[952], 1, [0, .1, .2, .3])(s)
    ref = np.column_stack((mu, sd))
    ratios, amplitudes = modes(4, 0)
    z = calculate(cutoff, grid, axial, drive, nb, ratios, amplitudes)
    coarse = statistics(z[:, 16:201:2])
    fine = statistics(z[:, 15:])
    report = dict(started_utc=started, elapsed_s=time.perf_counter()-clock,
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  chain_sha256_lf=CHAIN, pdf_sha256=PDF,
                  axial_MHz=axial, drive_MHz=drive, nbar=nb, nc=cutoff, ddof=1,
                  ratios=ratios.tolist(), end_amplitudes=amplitudes.tolist(),
                  max_frequency_error_MHz=float(max(abs(freq-grid))),
                  regular_count=len(grid)-2, tail_count=2,
                  coarse="0.14*j for j=8..100, 93 samples",
                  fine="0.07*j for j=15..200, 186 samples",
                  regular_coarse=errors(coarse[:-2], ref[:-2]),
                  regular_fine=errors(fine[:-2], ref[:-2]),
                  tail_coarse=errors(coarse[-2:], ref[-2:]),
                  tail_fine=errors(fine[-2:], ref[-2:]),
                  columns=["detuning_MHz", "coarse_mu", "coarse_delta",
                           "coarse_mu_minus_path", "coarse_delta_minus_path",
                           "fine_mu_minus_path", "fine_delta_minus_path"],
                  rows=np.column_stack((grid, coarse, coarse-ref, fine-ref)).tolist())
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
