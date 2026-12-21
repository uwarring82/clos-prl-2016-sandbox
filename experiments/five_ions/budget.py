# SPDX-License-Identifier: MIT
"""Plan sizes and costs from the archived phase timings. No random draws or evolution."""
import json
from math import ceil, pi, prod
from pathlib import Path
import sys

import numpy as np
from scipy.special import jv

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
from overlap import FIVE
from propagate import CUTS, TABLE3, weights

COUNTS = dict(main=64, low=16, bridge=16)
KHZ = tuple(FIVE["kHz"])


def terms(x):
    k = ceil(x + 10*x**(1/3) + 20)
    while k > 1 and max(abs(jv(k, x)), abs(jv(k-1, x))) < 1e-14:
        k -= 1
    return k


def budget():
    source = json.loads((ROOT / "bench/methods/results/n5.json").read_bytes())
    pilot = json.loads((ROOT / "results/low_signal/pilot.json").read_bytes())
    reference = source["runs"]["typical_converged"]
    prior = pilot["archived_replay_0_to_13"]
    if (TABLE3[5][2] != FIVE["nbar"] or tuple(reference["cutoffs"]) != CUTS["main"] or
            tuple(source["runs"]["typical_converged_minus2"]["cutoffs"]) != CUTS["low"] or
            pilot["draws_per_seed"] != 16 or any(v["workers"] != 8 for v in prior.values())):
        raise ValueError("Check prior records")
    previous = np.mean([r["seconds"] for r in prior.values()]) * 8 / 16 / reference["matvecs"]
    drive = TABLE3[5][1]
    omega = source["parameters"]["omega"]
    main_size = prod(c+1 for c in CUTS["main"])
    boxes = {}
    for box, count in COUNTS.items():
        cuts, w = CUTS[box], weights(box)
        size = prod(c+1 for c in cuts)
        cells = {}
        for d in KHZ:
            half = (sum(wj*c for wj, c in zip(omega, cuts, strict=True)) + d/1000 + drive)/2 + 1e-9
            cost = sum(steps*terms(2*pi*half/(rate*drive)) for steps, rate in ((480,40), (740,20)))
            hours = previous * count * cost * size / main_size / 3600
            cells[d] = dict(matvecs_per_draw=cost, worker_hours=round(float(hours), 3))
        boxes[box] = dict(cutoffs=list(cuts), dimension=2*size, mass=round(float(w.sum()), 12),
                          initial=round(float(w @ w), 14), draws=count, cells=cells,
                          worker_hours=round(sum(cell['worker_hours'] for cell in cells.values()), 3))
    total = sum(v["worker_hours"] for v in boxes.values())
    return dict(trajectories=sum(COUNTS.values())*len(KHZ), boxes=boxes,
                projected_worker_hours=round(total,3), projected_hours_eight_workers=round(total/8,3))


if __name__ == "__main__":
    print(json.dumps(budget(), indent=1, allow_nan=False))
