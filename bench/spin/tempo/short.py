# SPDX-License-Identifier: MIT
"""Reproduce the short-window diagnostic records in a fresh directory."""
from pathlib import Path
import subprocess
import sys

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=False)
runner = Path(__file__).with_name("run_tempo.py")
for dt, steps, power in [(0.04,11,6),(0.02,21,6),(0.01,42,6),(0.01,42,7),(0.01,42,8)]:
    for method, case in [("pt","zero"),("direct","zero"),("direct","plus"),("direct","minus")]:
        p = out / f"{method}_{case}_{int(100*dt):02}_{power}.json"
        print(p.name, flush=True)
        subprocess.run([sys.executable, "-I", str(runner), method, case,
                        str(dt), f"1e-{power}", str(p), "--steps", str(steps)], check=True)
