# Spin dynamics in the Clos model

The [frozen protocol](../../notes/2026-12-19-spin-benchmark-plan.md)
at `5a9f6bdc8c2f` defines the physics, sign convention, convergence
tests and stopping rules. These calculations used the same Linux
x86-64 AMD EPYC 9V74 cloud host with one BLAS thread per worker.
Shared-host wall times describe individual runs and include contention.
The solver target is the maximum absolute difference in the spin
expectation over 131 samples through 13 bare periods.

## One ion

| Method | Zero | +0.700 MHz | −0.700 MHz | Outcome |
|---|---:|---:|---:|---|
| [Julia tree TDVP](tree/stage0.md) | 1.09 × 10⁻⁶ | 1.36 × 10⁻⁶ | 3.37 × 10⁻⁷ | Passed both numerical criteria |
| [NIBA](niba/README.md) | 1.184 | 1.956 | 0.777 | Stopped after stage 0 |
| [TEMPO and PT-TEMPO](tempo/README.md) | Incomplete | Incomplete | Incomplete | Resource limited |

Pointwise differences and RMS values are in [scores.json](results/stage0/scores.json).
The signed contrast tests the sign of the physical detuning. Reversing
the sign of the **bath coupling** preserves the thermal spin trace in
this model. The [mapping check](mapping_check.py) at ±0.500 MHz remains
part of the history. The [new references](reference/README.md) include
both ±0.700 MHz and independent cutoff checks, including three ions.

![Spin traces with NIBA and Julia residuals on separate scales](results/stage0/signed.png)

## Historical and measured data

The dense solver and Julia tree predictions nearly coincide.
The measured discrepancy persists. The historical replay matches
the numerical file at its inferred parameters. Applying those same
parameters to the measurements changes the RMS only modestly. The
plot preserves the original 201 numerical and 100 measured points.
The measurement just before zero is outside the forward-time score.
No new model parameters were fitted.

![Native-time predictions and residuals for both original data files](results/stage0/native.png)

## Two- and three-ion Julia results

[Two ions](tree/two-ions.md) passed for all three detunings. The largest
error against ED was 0.000223. The actual degree-three junction first
appears in the [three-ion calculation](tree/paired3.json). Its primary
tree at rank 64 reached 0.002558 against ED, but moving from 48 to 64
changed the trace by 0.003063. The rank criterion was 0.001.

![Three-ion primary trace and dense ED comparison](tree/paired3.png)

The alternate grouping of modes 2 and 3 reached a maximum discrepancy
of 0.000714 in a single calculation. The [diagnostics](tree/terminal3_zero.json)
remain separate from the [primary score](tree/report3.json). See
[the checks and replay instructions](tree/README.md).

![Effects of rank, time step, oscillator cutoffs and grouping](tree/controls3.png)

## Independent four- and five-ion MPS references

The [cap-96 note](../../notes/2026-12-19-mps-96.md) reports late changes
of 0.00158 and 0.00156 from cap 64. Both exceed the 0.001 refinement
requirement. No candidate advanced to these tests or to the stress scan.

## Reproduction and audit

See the [ED reference instructions](reference/README.md), [Julia environment](tree/README.md),
[NIBA replay](niba/README.md) and [full-memory settings](tempo/protocol.md).
Use a scratch checkout for replays. Original runs pin the original inputs
by SHA-256. A fresh timing will change the record digest even when
the trace is identical.

Run the following checks from the repository root with Python,
NumPy, SciPy and Matplotlib. The first three commands test the original
records without requiring Julia or OQuPy. The fourth regenerates the
scores and figures in a separate directory.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I bench/spin/test_records.py
python -I bench/spin/niba/test_niba.py
python -I bench/spin/tree/check.py
python -I bench/spin/score.py replay-scores niba tree
```

OpenAI Codex prepared these exploratory calculations and controls for
human review. Code is MIT. Derived figures, notes and numerical results
use CC BY 4.0. Original source-data provenance and restrictions are
described in [PROVENANCE.md](../../PROVENANCE.md).
