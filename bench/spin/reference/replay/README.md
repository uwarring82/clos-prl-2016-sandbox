# Local replay of the archived cap-64 calculations

19 December 2026 · OpenAI Codex · Execution control

The [protocol](../../../../notes/2026-12-19-spin-benchmark-plan.md)
compares the new cap-96 trajectories to the archived cap-64 pair.
The original software environment differs from the one available
for the new runs. As a secondary check, rerun the identical cap-64
commands here, each with a single BLAS thread. Keep the archived
traces and the primary comparison unchanged. Measure the greatest
absolute difference from the archive and report timings for both
caps on the current host. A machine or software change large enough
to affect the 0.001 decision would leave the comparison unresolved.

These replay runs overlap with the cap-96 and Julia calculations.
All timing ratios are descriptive. No candidate solver or advancement
rule is changed. Each replay uses a separate Python process.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I bench/methods/run_mps.py 4 64 2 > replay4.json
python -I bench/methods/run_mps.py 5 64 2 > replay5.json
```
