# Research handoff · 20 December 2026

[Reading guide](notes/INDEX.md) · [Pre-release scope](RELEASE.md) · [18 December checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/blob/1110adac61c2/HANDOFF.md)

## Integrated evidence

The solver stack through `ebf3b27`, fresh-phase audit at `fdd68bb` and timing comparison at `65adb07` are included with their histories. Use the [cap-96 path amendment](bench/methods/CAP96.md) before replaying either run. The two sets of trace files differ, and both are retained. The [phase audit](notes/2026-12-19-phases.md) qualifies the initial five-ion typicality discrepancy. [Dense versus MPS timings](notes/2026-12-19-ed-mps.md) compare specific implementations at unequal accuracy.

## Fig. 4(b) checkpoint

The integrated baseline is the [v0.1.0 pre-release](https://github.com/uwarring82/clos-prl-2016-sandbox/releases/tag/v0.1.0). The [protocol](notes/2026-12-20-fig4-time-plan.md) was frozen at `c8f0eaf7b2b9` and stamped before execution at `65fb83a094a0`. The [results](notes/2026-12-20-fig4-time.md) cover 72 ED runs and all 36 distinct settings without exclusions. The within-count change is +0.06231 in tier 1 and +0.12106 with four ions included. Both matched-window predictors miss their target. Verify with the two commands below.

```sh
python -I tools/verify_notes.py 2026-12-20-fig4-time-plan 2026-12-20-fig4-time
python -I experiments/fig4time/verify_fig4.py
```

## Four-ion returns at cutoffs 7 and 8

The [cutoff protocol](notes/2026-12-20-fig4-return-plan.md) and [result](notes/2026-12-20-fig4-return.md) are both stamped. All 18 new runs used `a8160bc29344`. Review the [cell table](results/fig4return/dimensions.csv) and [signed contributions](results/fig4return/score.json) together. The only two-step pass is the component definition at +0.50 MHz and six periods. Its 6→7 dynamics contribution of +0.783 percentage points is offset by the ensemble change, leaving +0.4964%. Keep the four-ion slope labelled box-sensitive. At infinity the largest 7→8 component change remains 7.062%.

```sh
python -I tools/verify_notes.py 2026-12-20-fig4-return-plan 2026-12-20-fig4-return
python -I experiments/fig4return/verify_return.py
```

Stop the four-ion dense sweep here. On the old preparation the component dynamics term still contributes 2.40–6.43 percentage points at infinity. At 12 periods the ensemble dominates the mixed shift. Preserve the earlier normalised verdict alongside the newer raw-weight analysis.

## Mixed overlap and fresh detunings

The [protocol](notes/2026-12-20-mix-plan.md) and [20 predictions](notes/2026-12-20-mix-lock.md) were DFN-stamped before their respective passes. The [results](notes/2026-12-20-mix-results.md) favour mixed dimension for thermal spin SD at both horizons. Detuning interpolation beats both definitions. A pooled exponent near 0.62 coexists with a within-count exponent near 1.09 at infinity. Three ions at +0.903 MHz still show a 0.612% raw component shift. Inspect the [thermal brackets](results/fig4fresh/audit.json) separately from the dynamics checks.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-20-mix-plan 2026-12-20-mix-lock 2026-12-20-mix-results
python -I experiments/fig4fresh/audit.py verify
python -I experiments/fig4fresh/independent.py
python -I experiments/fig4fresh/verify_mixed.py results/fig4fresh/mixed.json
```

All eight small mixed-overlap checks pass. Next freeze a larger **fixed-support** comparison for the raw overlap, preserving transitions between distinct prepared Fock states. Use a separate propagation basis and test changes to that basis before attributing a residual to sampling. At four ions the total-excitation cap of 16 is promising as initial support only. No dynamics with that projection have been validated. A finite-time return calculation alone cannot validate the infinite-time coordinate.

At one to three ions, refine the sampling rate for the nine six-period SDs that missed 1%. The high-dimension five-ion points remain open.

## Independent method work

Revisit the [three-ion tree](notes/2026-12-19-spin-multi.md) only after fixing a transferable tree rule and varying padding or the linear algebra environment. A single regrouping improvement or repeat pair cannot separate sensitivity to implementation from convergence. Test discarded-weight control in the MPS. Keep the original pointwise failures in the record even when an observable is less sensitive.

The [figure provenance issues](https://github.com/uwarring82/clos-prl-2016-sandbox/issues) remain open. Obtain human scientific review, co-author notice and rights clarification for anchor data before a DOI deposit.
