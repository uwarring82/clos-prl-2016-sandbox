# SPDX-License-Identifier: MIT
"""Rerun the mixed overlap benchmark and compare all stored fields except timings."""
import json
from math import isclose, isfinite
from pathlib import Path
import subprocess
import sys


def compare(stored, replay, key="record"):
    if type(stored) is not type(replay):
        raise ValueError(f"{key} type changed")
    if isinstance(replay, dict):
        if stored.keys() != replay.keys():
            raise ValueError(f"{key} fields changed")
        for field, value in replay.items():
            if field in ("matrix_free_seconds", "reference_and_scoring_seconds"):
                if not (isfinite(stored[field]) and stored[field] > 0):
                    raise ValueError(f"{key}/{field} invalid timing")
                continue
            compare(stored[field], value, f"{key}/{field}")
    elif isinstance(replay, list):
        if len(stored) != len(replay):
            raise ValueError(f"{key} length changed")
        for i, value in enumerate(replay):
            compare(stored[i], value, f"{key}/{i}")
    elif isinstance(replay, float) and key.rsplit("/", 1)[-1] not in (
            "chebyshev_tol", "lag_limit", "purity_limit"):
        if not isclose(stored, replay, rel_tol=2e-11, abs_tol=2e-12):
            raise ValueError(f"{key} stored {stored}, replayed {replay}")
    elif stored != replay:
        raise ValueError(f"{key} stored {stored}, replayed {replay}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_mixed.py path/to/mixed.json")
    stored = json.loads(Path(sys.argv[1]).read_bytes())
    program = Path(__file__).with_name("mixed.py")
    replay = subprocess.check_output([sys.executable, "-I", str(program)])
    compare(stored, json.loads(replay))
    print("Mixed overlap benchmark reproduced, including failed checks if any.")
