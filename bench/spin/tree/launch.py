# SPDX-License-Identifier: MIT
"""Launch one isolated Julia stage-0 process. Instantiate the local project first."""
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def launch(name="stage0.jl"):
    args = ["julia", "--threads=1", "--startup-file=no", "--pkgimages=no", "-O1",
            f"--project={HERE}", str(HERE / name)]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", JULIA_NUM_THREADS="1", GKSwstype="100")
    env["TREE_START"] = str(time.time())
    subprocess.run(args, cwd=HERE, env=env, check=True)


if __name__ == "__main__":
    launch()
