# Research handoff · 21 December 2026

[Reading guide](notes/INDEX.md) · [Pre-release scope](RELEASE.md) · [18 December checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/blob/1110adac61c2/HANDOFF.md)

## Five-ion execution

**Frozen and unrun.** Start a fresh results branch from the receipt-bearing head of `plan/five-ion-relaxation`. Read the [protocol](notes/2026-12-21-five-plan.md) and [forecast amendment](notes/2026-12-20-prep-amend.md). DFN stamped the protocol at 09:09:10 UTC on 21 December 2026. Verify all 28 hashes before sampling. The calibration applies to other ion counts. The five-ion spin intervals have no direct coverage test.

The [cost projection](results/five_ions/budget.json) is about **116 worker-hours** for 448 main trajectories and 224 paired controls. Allow roughly 14½ hours on eight comparable workers or 58 hours on two, plus overhead. Check the available wall time and storage. Use a persistent directory and save completed parts as the run progresses. Keep all logs, including interrupted attempts.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/five_ions
out=results/five_ions
python -I tools/verify_notes.py 2026-12-21-five-plan
replay=$(mktemp)
python -I "$p/budget.py" > "$replay"
cmp "$replay" "$out/budget.json"
rm "$replay"
for t in "$p"/test_*.py; do python -I "$t"; done
# On the results branch, with a suitable worker count
python -I "$p/run.py" all "$out/study" --workers 8
python -I "$p/run.py" score "$out/study" > "$out/score.json"
```

The [driver](experiments/five_ions/run.py) validates completed parts on restart. To distribute work, replace the `all` invocation with disjoint jobs such as `python -I "$p/run.py" cell "$out/study" 200 main --part 0 --workers 2`. Use all seven settings, parts 0–7 for main and 0–1 for low and bridge. Preserve the exact seed rule. Do not select, replace or augment draws. Score once all 84 JSON parts are present. Write the score **outside** the parts directory.

Commit the score before the audit. Independently recompute the 200 kHz statistics from saved paths, including paired deletions, nested lag integrals and box comparisons. Report signed intervals, the separate upper bound, flags and all seven outcomes. Use the actual completion times in the part files. Verify and timestamp the resulting note. A four-ion cutoff-8 purity calculation remains separate.

## Low-signal calibration

The [calibration](notes/2026-12-21-low-signal-results.md) is complete. All positive-signal criteria passed. The separate zero-boundary check failed with 99.0% coverage at start 45. See the [pointwise counts and interpretation](PROVENANCE.md#low-signal-record-check). For the weak-signal variance at start 45, coverage was 94.6% and resolution 84.4%. These percentages describe four-ion noise at 16 draws.

For a signed variance interval [L, U], resolve an SD only if L > 0. If L ≤ 0 ≤ U, report √U as the upper endpoint. If U < 0, keep the signed interval and flag it as having no physical intersection. A paired change in variance is a separate quantity. Declare a decline only if its upper endpoint is negative.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/low_signal
work=$(mktemp -d)
python -I tools/verify_notes.py 2026-12-21-low-signal-plan 2026-12-21-low-signal-results
python -I "$p/run.py" score results/low_signal/calibration > "$work/score.json"
python -I "$p/check_windows.py" "$work/score.json"
python -I "$p/audit.py" > "$work/audit.json"
```

## Spin relaxation

The [20-setting ED study](notes/2026-12-21-relax-results.md) is complete. Read the [frozen protocol](notes/2026-12-20-relax-plan.md), [supplements](notes/2026-12-20-relax-amend.md) and [record clarifications](PROVENANCE.md#relaxation-record-check) together. The four-ion ratio of local SDs at 21–25 versus 9–13 is 0.643 across five detunings. Both criteria hold in all six frozen cases and the cutoff-7 checks. Every late window is compared with 9–13. A rise between neighbouring windows is compatible with the sustained label.

Periods 33–37 are the first sampled window in which all five four-ion SDs lie inside their respective late-time central 95% ranges. All remain inside through 45–49. This observation is descriptive. The sample cannot locate an equilibration time or exclude later coherent beats. The mixed purity excess at 12 periods reaches 5.51% at +857 kHz. The near-resonance pilot was too narrow to establish saturation across detunings.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/relax
work=$(mktemp -d)
python -I tools/verify_notes.py 2026-12-20-relax-plan 2026-12-20-relax-amend 2026-12-21-relax-results
python -I "$p/score.py" results/relax/runs > "$work/score.json"
cmp "$work/score.json" results/relax/score.json
python -I "$p/supplement.py" table results/relax > "$work/supplement.json"
cmp "$work/supplement.json" results/relax/supplement.json
# Independent rescore plus one complex diagonalisation at +657 kHz
python -I "$p/audit.py" > "$work/audit.json"
```

## Five-ion forecasts to preserve

Read the [forecast amendment](notes/2026-12-20-prep-amend.md) alongside the [locked predictions](notes/2026-12-20-prep-lock.md) and [results](notes/2026-12-20-prep-results.md). The full model failed twice. With occupations varied at fixed Hamiltonian, the preparation term alone gave log-SD change RMSE 0.0152 at infinity and 0.1719 at 12 periods. The frozen gain correction worsened every scale arm. The between-count fit cannot distinguish all effects of ion count, preparation and bath energy.

- **Retain the original G and mixed-dimension ranges** at all seven detunings. The SD centres remain conditional comparison values. Retire 0.06282 as the 12-period planning estimate. Do not infer a new absolute level from paired changes.
- The [archived traces](results/fig4prep/five_check.json) are at zero detuning and 10 intervals per period. The seven settings use 0.20–1.60 MHz and 20 intervals per period. No mixed gain can be inferred from spin traces alone.

```sh
python -I tools/verify_notes.py 2026-12-20-prep-plan 2026-12-20-prep-lock 2026-12-20-prep-results 2026-12-20-prep-amend
python -I experiments/fig4prep/test_forecast.py
python -I experiments/fig4prep/test_thermal.py
python -I experiments/fig4prep/audit.py
python -I experiments/fig4prep/five_check.py
```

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

All eight small mixed-overlap checks pass with explicit Fock columns. Omitting transitions between distinct prepared Fock states lost 20–35% of integrated purity on these supports. At four ions the total-excitation cap of 16 is promising as initial support only. No dynamics with that projection have been validated. A finite-time return calculation alone cannot validate the infinite-time coordinate.

At one to three ions, refine the sampling rate for the nine six-period SDs that missed 1%. The high-dimension five-ion points remain open.

## Independent method work

Revisit the [three-ion tree](notes/2026-12-19-spin-multi.md) only after fixing a transferable tree rule and varying padding or the linear algebra environment. A single regrouping improvement or repeat pair cannot separate sensitivity to implementation from convergence. Test discarded-weight control in the MPS. Keep the original pointwise failures in the record even when an observable is less sensitive.

The [figure provenance issues](https://github.com/uwarring82/clos-prl-2016-sandbox/issues) remain open. Obtain human scientific review, co-author notice and rights clarification for anchor data before a DOI deposit.
