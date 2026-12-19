# SPDX-License-Identifier: MIT
"""Check Figure 6 x coordinates of Clos et al. (arXiv v2). OpenAI Codex, 2026-12-18."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import platform
import time
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from clos_figure_check import PDF, axis, checked, fitz, markers, rms


def fig6(pdf):
    """Use the Figure 6 caption (all mean occupations 1) and Table II cutoffs."""
    with fitz.open(checked(pdf, PDF)) as doc:
        page = doc[9].get_drawings()
    if len(page) != 435 or len(page[316]['items']) != 12:
        raise ValueError('Recheck Figure 6 drawing indices')
    labels = np.arange(6)/5
    scale = axis(page[316], 0, labels)
    ticks = [a[1].x for a in page[316]['items'][::2]]
    np.testing.assert_allclose(scale(ticks), labels, atol=4e-6, rtol=0)
    # First of four error-bar paths gives the symbol center (x).
    # In each color group the PDF draws the largest cutoff first.
    # N=3 and 5 use separate fill and stroke paths for each symbol.
    rows = []
    for n, (nc, start, step) in enumerate([(20, 321, 1), (20, 341, 1), (20, 361, 2),
                                           (12, 401, 1), (7, 413, 2)], 1):
        bars = page[4*len(rows):4*(len(rows)+nc):4]
        symbols = page[start:start+step*nc:step]
        x = np.array([b['items'][0][1].x for b in bars])
        np.testing.assert_allclose(x, markers(symbols)[0], atol=.0011, rtol=0)
        if not np.all(np.diff(x) < 0):
            raise ValueError('Unexpected order of Figure 6 paths')
        for c, observed in enumerate(scale(x[::-1]), 1):
            half = (1-.5**((c+1)/2))**n
            finite = half / (1-.5**(25.5 if n == 5 else 50.5))**n
            rows.append([n, c, float(observed), half, finite, (1-.5**(c+1))**n])
    cols = ['N', 'cutoff', 'x_pdf', 'half', 'half_finite', 'ordinary']
    a = np.array(rows)
    errors = {}
    for key, values in zip(cols[3:], a[:, 3:].T, strict=True):
        delta = values-a[:, 2]
        errors[key] = dict(rms=rms(delta), max_abs=float(max(abs(delta))),
                           within_5e_6=int(sum(abs(delta) < 5e-6)))
    return dict(author_pdf=PDF, pymupdf=fitz.__version__, tick_x_pt=ticks,
                count=len(rows), errors=errors, columns=cols, rows=rows)


if __name__ == '__main__':
    start = time.perf_counter()
    result = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                  python=platform.python_version(), numpy=np.__version__)
    result.update(fig6(Path(sys.argv[1])))
    result['elapsed_s'] = time.perf_counter()-start
    print(json.dumps(result, indent=2, allow_nan=False))
