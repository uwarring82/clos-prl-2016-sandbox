# Julia tree benchmark

The [one-ion result](stage0.md) summarizes candidate B. The [one-ion protocol](protocol.md) fixes the preselected stage-0 settings. See [the multi-ion settings](stage1-protocol.md) for the conditional stage-1 runs. All times are in bare periods unless a unit is given. The protocols, scripts, records and the frozen reference files are sufficient to audit the comparison without installing Julia.

## Reproduce

Use the Julia 1.10.14 Linux x86-64 binary with the supplied project and manifest. Run from this directory in a scratch checkout with matching reference JSON files. Use Python 3 for the launcher and score checks. The cache step is required only once. The measured process times exclude package download and cache preparation. Launching with one thread and disabling native package images makes compilation in the benchmark process visible. No plot backend or GPU is required.

```sh
export JULIA_NUM_THREADS=1 JULIA_NUM_PRECOMPILE_TASKS=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 GKSwstype=100
export JULIA_HEAP_SIZE_HINT=1250M JULIA_PKG_PRECOMPILE_AUTO=0
julia --startup-file=no --threads=1 --pkgimages=no -O1 --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile(;strict=true)'
python -I launch.py
python -I check.py > report.json
```

The one-ion run rewrites `runs/` and `trace.json`. To verify archived results without a simulation, run `python -I check.py` and compare the output to `report.json`. The two- and three-ion drivers check that stage 0 passed. Use the next commands with the corresponding frozen dense reference files.

```sh
python -I launch1.py 2
python -I check1.py 2 --save
python -I launch1.py 3
python -I check1.py 3 --save
```

Each completed multi-ion simulation writes one JSON record to `runs2/` or `runs3/`. Matching completed files are reused. For a fresh measurement start in a clean output directory. The Julia driver's hashes include the stage-0 report. After a rerun with different timings this hash will change, so do not mix the original multi-ion records with a new stage-0 report.

In the two-ion run, the physical state graph is a chain with the spin in its middle. The three-ion topology is the first with a degree-three junction. The two-ion cost is therefore a chain result even though both drivers use the tree implementation. The three-ion timing includes the junction contractions.

The stage-1 score script prints all available diagnostics. The `--save` option writes the summary and any completed candidate traces. It leaves incomplete cases flagged and scores only the last independent refinements. A numerical shape comparison is provided separately for three ions.

Run `python -I test_check1.py` against the archived two- and three-ion records for negative controls. These tests remove a low-cap run, omit a detuning or alternate tree, and tamper with model and topology metadata in memory.

The memory figure in a run record is the process high-water mark to that point. Rows share compiled methods and prior allocations. The first row of each process starts cold after package-cache preparation. The [three-ion restart](resumption.md) begins another process at cap 64. The Julia compilation counter can include compilation inside libraries. The external wall time is the appropriate end-to-end measure.

Code is MIT. Benchmark notes and numerical outputs use the repository's CC BY 4.0 terms. Julia dependencies retain their respective licenses.

See [the two-ion result](two-ions.md) for all signed checks. If cap 64 is reached without passing the rank check, [terminal controls](terminal-protocol.md) describe a separate sensitivity study. After both primary reports exist, one can launch the conditional three-ion controls with `python -I terminal.py 3 zero --run step cutoff shape --save`. Omit `--run` and its values to read existing diagnostics without launching Julia. The driver requires an unresolved final cap change and leaves the primary decision unchanged.

## Audit the three-ion calculation

The archived primary cap-64 trajectory is in [runs3](runs3/).
[Paired traces](paired3.json) use it as an unresolved estimate.
The primary [report](report3.json) marks the set incomplete because
its rank increment exceeded 0.001, so the primary refinement loop stopped.
The [control results](terminal3_zero.json) use separate trajectories.
The [paired replay](replay3.md) checks host sensitivity. It cannot change
the original decision. The controls ran concurrently, each in a fresh
process on one runner. The speed of those processes cannot be compared
directly with the primary calculation.

Run these in this directory to audit the records and reproduce the plots.
The last command checks the two- and three-ion scores, signed contrast,
controls, separate rank replay and original primary outcome.

```sh
python -I check1.py 3
python -I terminal.py 3 zero
python -I replay_check.py
python -I plot_multi.py 3 three-ions.png
python -I paired.py 3 paired3
python -I audit_multi.py --plot controls3.png > controls3.json
```
