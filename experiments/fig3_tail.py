# SPDX-License-Identifier: MIT
"""Check the two high-detuning N=4 knots with alternative finite cutoffs.

Run after reviewing the signed four.json input. The largest matrix has
dimension 4802. Prepared with OpenAI Codex, 2026-12-18.
"""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
import time

import numpy as np

HERE = Path(__file__).resolve()
sys.path.insert(0, str(HERE.parent))
from fig3_modes import EXTRA, ROOT, calculate, errors, statistics


def main():
    clock = time.perf_counter()
    path = ROOT / "results/fig3/four.json"
    baseline = json.loads(path.read_text())
    rows = np.array(baseline["rows"])
    np.testing.assert_array_equal(rows[-2:, 0], EXTRA)
    # Recover the path estimates from the signed model and model-minus-path.
    ref = rows[-2:, 1:3]-rows[-2:, 3:5]
    report = dict(started_utc=datetime.now(timezone.utc).isoformat(),
                  script_sha256=sha256(HERE.read_bytes()).hexdigest(),
                  baseline_sha256=sha256(path.read_bytes()).hexdigest(),
                  detuning_MHz=EXTRA.tolist())
    for nc in (3, 4, 6):
        z = calculate(nc, EXTRA, baseline["axial_MHz"], baseline["drive_MHz"],
                      baseline["nbar"], np.array(baseline["ratios"]),
                      np.array(baseline["end_amplitudes"]))
        for sampling, signal in [("coarse", z[:, 16:201:2]), ("fine", z[:, 15:])]:
            pred = statistics(signal)
            report[f"nc{nc}_{sampling}"] = dict(samples=signal.shape[1], **errors(pred, ref),
                                                mu_delta=pred.tolist())
    report["elapsed_s"] = time.perf_counter()-clock
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
