# SPDX-License-Identifier: MIT
"""Run the selected Julia stage-1 ion count. Reuse matching completed records."""
import argparse
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def launch(n, max_cap):
    args = ["julia", "--threads=1", "--startup-file=no", "--pkgimages=no", "-O1",
            f"--project={HERE}", str(HERE / "stage1.jl"), str(n)]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", JULIA_NUM_THREADS="1", GKSwstype="100",
               TREE_MAXCAP=str(max_cap))
    env["TREE_START"] = str(time.time())
    subprocess.run(args, cwd=HERE, env=env, check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, choices=(2, 3))
    p.add_argument("--max-cap", type=int, choices=(24, 32, 40, 48, 64), default=64)
    launch(**vars(p.parse_args()))
