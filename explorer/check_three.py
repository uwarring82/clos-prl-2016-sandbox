"""Sparse independent comparison at the three-ion Table II cutoff."""
from pathlib import Path
import json
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from presets import preset
from reference import reference

if __name__ == "__main__":
    start = time.perf_counter()
    config = dict(preset(3), nc=11)
    indices = [20, 60, 130, 260]
    report = dict(config=config, indices=indices, **reference(config, indices))
    print(json.dumps(report, allow_nan=False, indent=2))
    print(f"{time.perf_counter() - start:.2f} s", file=sys.stderr)
