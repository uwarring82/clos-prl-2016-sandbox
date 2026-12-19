"""Sensitivity of the revival example to the Fock cutoff, in the same model."""
import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from presets import preset
from reference import reference

if __name__ == "__main__":
    start = time.perf_counter()
    runs = []
    for n, nc in [(2, 10), (2, 20), (3, 6), (3, 11)]:
        c = dict(preset(n), nc=nc)
        indices = [59, 60]
        result = reference(c, indices, with_entanglement=True)
        runs.append(dict(config=c, indices=indices, **result))
        print(f"N={n} cutoff={nc} cumulative {time.perf_counter()-start:.2f} s",
              file=sys.stderr, flush=True)
    print(json.dumps(runs, indent=2, allow_nan=False))
