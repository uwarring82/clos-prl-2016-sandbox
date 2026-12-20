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

For a follow-up, first test matrix-free lag integration against the archived finite spectral results for a fixed box and initial support. Include the mixed cross terms. Check component sampling separately from integration before inversion. Keep the ensemble change visible when enlarging the box. A finite-time return calculation alone cannot validate an infinite-time coordinate. Freeze the next selection and accuracy rules before running it.

At one to three ions, refine the sampling rate for the nine six-period SDs that missed 1%. The high-dimension five-ion points remain open.

## Independent method work

Revisit the [three-ion tree](notes/2026-12-19-spin-multi.md) only after fixing a transferable tree rule and varying padding or the linear algebra environment. A single regrouping improvement or repeat pair cannot separate sensitivity to implementation from convergence. Test discarded-weight control in the MPS. Keep the original pointwise failures in the record even when an observable is less sensitive.

The [figure provenance issues](https://github.com/uwarring82/clos-prl-2016-sandbox/issues) remain open. Obtain human scientific review, co-author notice and rights clarification for anchor data before a DOI deposit.
