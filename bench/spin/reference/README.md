# Fixed references for the spin benchmarks

The [timestamped plan](../../../notes/2026-12-19-spin-benchmark-plan.md)
specifies spin up, equal masses, end coupling, 131 samples through
13 bare periods and ordinary MHz. The one-ion records use the original
two native time axes in addition. This directory contains simulation
outputs. The two measured columns and the historical trace embedded
in the records are copied from the repository inputs.

## Reference sensitivity

Each entry gives a maximum absolute change of the spin expectation on
the full 131-point grid. Dense ED uses a projected displacement.
The mapped comparison uses a linear coupling in a truncated oscillator
and the positive static term on the down branch. Projection and the
unitary change of frame need not commute.

| Ions | Detuning in MHz | Cutoff change | Maximum | Period | Mapped versus ED at higher cutoff |
|---:|---:|---|---:|---:|---:|
| 1 | 0 | 22 → 60 | 1.19 × 10⁻⁷ | 11.3 | 1.11 × 10⁻¹² |
| 1 | +0.700 | 22 → 60 | 1.22 × 10⁻⁷ | 9.9 | 1.65 × 10⁻¹² |
| 1 | −0.700 | 22 → 60 | 7.43 × 10⁻⁸ | 9.9 | 8.86 × 10⁻¹³ |
| 2 | 0 | 16 → 22 | 2.89 × 10⁻⁵ | 12.0 | 1.43 × 10⁻⁶ |
| 2 | +0.700 | 16 → 22 | 1.55 × 10⁻⁵ | 12.5 | 1.82 × 10⁻⁶ |
| 2 | −0.700 | 16 → 22 | 1.20 × 10⁻⁵ | 12.4 | 4.99 × 10⁻⁷ |
| 3 | 0 | 13 → 14 | 1.96 × 10⁻⁴ | 5.3 | Not evaluated |

Use cutoff 22 for both [one ion](stage0.json) and [two ions](n2.json)
and cutoff 14 for [three ions](n3.json). The three-ion peak occurs
outside the three times highlighted in the earlier assessment. Both
cutoffs were evaluated over the entire interval. These are sensitivity
checks and provide no rigorous bound on the remaining error.

At one ion the signed contrast between the two predictions reaches
0.806. At zero detuning the nominal model has RMS 0.09466 against all
201 numerical values, while the separate retrospective finite-oscillator
reconstruction gives 3.90 × 10⁻¹⁴. Against the 99 forward measurements
these two RMS residuals are 0.15984 and 0.15718 respectively. The
measurement before zero is retained with a separate flag. The historical
replay parameters were inferred from the archive and were fixed before
these runs. The fit to the archived calculation does not identify the
original driver or resolve the experimental discrepancy.

## Replay

Run each calculation in its own process from the repository root.
Keep outputs in a fresh directory. On this shared Linux x86-64 host
Python 3.12.16 used NumPy 2.3.5 and SciPy 1.17.0. The three-ion
calculation peaked at about 3.47 GiB RSS.

```sh
set -eu
mkdir replay-ed
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I bench/spin/reference/stage0.py > replay-ed/stage0.json
python -I bench/spin/reference/stage1.py 2 > replay-ed/n2.json
python -I bench/spin/reference/stage1.py 3 > replay-ed/n3.json
```

Timings include other workloads on this host. Compare the numerical
arrays separately from the timing and platform fields. Candidate runs
pin the exact input records they read, including the reference metadata.
