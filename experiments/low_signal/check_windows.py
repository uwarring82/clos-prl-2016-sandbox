# SPDX-License-Identifier: MIT
"""Retrospective boundary counts from the published calibration, with no simulation."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import t

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "experiments/fig4fresh"))
from verify_mixed import compare

DATA = ROOT / "results/low_signal/calibration"
STARTS = (21, 33, 37, 41, 45)


def report():
    score = json.loads((DATA / "score.json").read_bytes())
    rows = []
    for khz in (57, 257, 457, 657, 857):
        for part in range(10):
            obj = json.loads((DATA / f"n4_{khz}/part{part:02}.json").read_bytes())
            if obj["cell"] != [4, khz] or obj["batches"] != list(range(20*part, 20*(part+1))):
                raise ValueError("Incorrect cell or batch IDs")
            rows.extend(obj["spin"])
    y, v, se, _ = np.array([[r[f"zero/V{a}"] for a in STARTS] for r in rows]).T
    if y.shape != (5, 1000) or np.any(y != 0):
        raise ValueError("Invalid boundary truth")
    half = t.ppf(.975, 15)*se
    positive, negative = v-half > 0, v+half < 0
    by_start = {}
    for i, a in enumerate(STARTS):
        counts = dict(lower_positive=int(positive[i].sum()), upper_negative=int(negative[i].sum()),
                      includes_zero=int((~(positive[i] | negative[i])).sum()))
        ref = score["spin"]["4"]["pooled"][f"zero/V{a}"]
        if any(ref[k]["count"] != c for k, c in counts.items()):
            raise ValueError("Boundary counts disagree")
        by_start[a] = counts
    # Mean plug-in minus cross-draw variance estimates noise in the batch mean.
    def excess(name):
        return float(np.mean([r[name][3] - r[name][1] for r in rows]))
    return dict(batches=len(rows), zero_by_start=by_start,
                any_positive=int(positive.any(axis=0).sum()), any_negative=int(negative.any(axis=0).sum()),
                plugin_minus_cross={k: excess(k) for k in ("physical/V45", "weak/V45", "physical/D45")})


if __name__ == "__main__":
    if len(sys.argv) > 1:
        compare(json.loads((DATA / "score.json").read_bytes()), json.loads(Path(sys.argv[1]).read_bytes()))
    print(json.dumps(report(), indent=1, allow_nan=False))
