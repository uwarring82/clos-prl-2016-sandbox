"""Generate the instant-start browser data with the complex SciPy solver."""
import json
import math
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reference import reference

ROOT = Path(__file__).resolve().parent


def preset(n):
    w1, drive, means, cutoff = {
        1: (0.724, 0.73, [0.8], 20),
        2: (0.707, 0.95, [0.3, 1.0], 20),
        3: (0.707, 1.28, [0.6, 1.1, 0.9], 6),
    }[n]
    ratios = [1, math.sqrt(3), math.sqrt(29 / 5)][:n]
    inverse_b2 = {1: [1], 2: [2, 2], 3: [3, 2, 6]}[n]
    return dict(N=n, nc=cutoff, drive=drive, det=0,
                omega=[w1 * r for r in ratios],
                eta=[0.54 / math.sqrt(r * m) for r, m in zip(ratios, inverse_b2)],
                nbar=means, cycles=13, steps=261, spin=1)


if __name__ == "__main__":
    for n in (list(map(int, sys.argv[1:])) or [1, 2, 3]):
        config = preset(n)
        start = time.perf_counter()
        data = reference(config, range(config["steps"]))
        out = ROOT / f"preset{n}.json"
        out.write_text(json.dumps(dict(config=config, **data), allow_nan=False,
                                  separators=(",", ":")) + "\n", encoding="utf-8")
        print(out.name, f"{time.perf_counter()-start:.2f} s", flush=True)
