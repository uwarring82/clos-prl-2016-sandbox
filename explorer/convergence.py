"""Probe selected Fig. 2(a) preset samples at two cutoffs per ion count.

Run from the repository root with
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I explorer/convergence.py > explorer/convergence.json
The finite differences at four times are diagnostics, not error bounds.
"""

import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from presets import preset
from reference import reference

INDICES = [20, 60, 130, 260]
CUTOFFS = {1: (20, 25), 2: (10, 20), 3: (6, 7)}


def compare(n, low, high):
    config = preset(n)
    if config["nc"] not in (low, high):
        raise ValueError("update the compared cutoffs to include the active preset")
    coarse, fine = [reference(dict(config, nc=nc), INDICES) for nc in (low, high)]
    rows = []
    for index, a, b in zip(INDICES, coarse["frames"], fine["frames"], strict=True):
        if a["t"] != b["t"]:
            raise ValueError("cutoff comparison requires the same time grid")
        rows.append(dict(index=index, time_us=a["t"],
                         z=abs(a["z"] - b["z"]),
                         max_pair_bits=max(abs(x-y) for x, y in zip(a["mi"], b["mi"], strict=True)),
                         total_bits=abs(a["total"] - b["total"]),
                         max_channel_per_us=max(abs(x-y) for x, y in zip(a["curr"], b["curr"], strict=True)),
                         net_current_per_us=abs(sum(a["curr"]) - sum(b["curr"]))))
    return dict(preset=config, cutoffs=[low, high],
                retained=[coarse["retained"], fine["retained"]],
                deff=[coarse["deff"], fine["deff"]],
                absolute_differences=rows)


def main():
    sources = ["explorer/convergence.py", "explorer/presets.py", "explorer/reference.py",
               "numerics/clos_ed.py"]
    digests = {name: hashlib.sha256((HERE.parent / name).read_bytes()).hexdigest()
               for name in sources}
    report = dict(
        scope="Four selected times only. Finite cutoff differences are not error bounds.",
        convention="Paired values follow cutoff order. Pair and channel differences take the largest absolute difference across all edges or current masks at the given time.",
        python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
        source_sha256=digests, comparisons=[])
    for n, (low, high) in CUTOFFS.items():
        start = time.perf_counter()
        report["comparisons"].append(compare(n, low, high))
        print(f"N={n}, cutoffs {low} and {high}, {time.perf_counter()-start:.3f} s",
              file=sys.stderr)
    print(json.dumps(report, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
