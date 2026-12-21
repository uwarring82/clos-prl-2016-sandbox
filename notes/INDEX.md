# Reading guide

[Figure provenance](#figure-provenance) · [Spin and modes](#spin-and-modes) · [Spin relaxation](#spin-relaxation) · [Calibration](#low-signal-calibration) · [Observation windows](#observation-windows) · [Solver studies](#solver-studies) · [Verification](#verification)

Start with [the Fig. 2 replay](2026-12-18-fig2-archive.md) for a numerical check or [open the explorer](../explorer/index.html) for a physical question. For thermalisation, compare the [Fig. 4 review](2026-12-18-review.md) of the published symbols with the [simulations through period 49](#spin-relaxation).

## Figure provenance

These are retrospective reconstructions. The [comparison with the manuscript](2026-12-18-comparison.md) uses [arXiv v2](https://arxiv.org/abs/1509.07712v2). The final APS paths, sampling masks and some historical drivers remain open. See the [redrawn comparison](../results/figures/Clos-2016-figure-comparison.pdf), [extraction script](../experiments/clos_figure_check.py) and [issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3).

- **Fig. 2(a) · [One-ion archive](2026-12-18-fig2-archive.md).** The [replay](../experiments/fig2_archive.py) compares seven settings against [201 numerical samples](../numerics/params/ref/1ion_wz0_num_nc20.dat). The nominal RMS is 0.09466. The inferred finite oscillator at cutoff 10 gives 3.90 × 10⁻¹⁴. The [record](../results/fig2_archive/2026-12-18.json) includes a direct-propagation control. [Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1) tracks the conflict with the stated cutoff of 20.
- **Fig. 3 · [Tables and figure paths](2026-12-18-fig3.md).** The old tables include the transient. The solid curves favour a later start and detuning-dependent cutoffs. The final four-ion pairs at 2.78 and 2.86 MHz remain unexplained. Compare [one ion](../experiments/fig3_provenance.py), [two and three ions](../experiments/fig3_modes.py), [four ions](../experiments/fig3_four.py), [the tail](../experiments/fig3_tail.py) and [the dashed series](../experiments/fig3_legacy_links.py) with the [records](../results/fig3/). Two of 58 Fig. 4 symbols fall outside the [strict selection rule](../experiments/fig4_selection.py).
- **Fig. 4 · [Effective dimension](2026-12-18-deff.md).** The [historical polynomial](../experiments/deff_history.py) reproduces all 1,096 July 17 rows tested out of 1,415 available. See the [comparison plot](../results/deff/comparison.png), [records](../results/deff/) and [source search](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7).
- **Fig. 4 · [Population coordinate](2026-12-18-population.md).** At five ions and cutoff 7, normalised square roots of thermal weights give 0.642883, while the retained thermal probability is 0.934525. The inferred convention concerns extrapolation only. The last two sweep values reproduce 65 of 82 summary centres and half-widths within 10⁻⁶. See the [calculation](../experiments/fig4_population.py), [Fig. 6 check](../experiments/fig6_population.py), [Fig. 1 control](../experiments/fig1_population.py) and [records](../results/population/).
- **Fig. 4(b) · [Scaling sensitivity](2026-12-18-scaling.md) and [independent review](2026-12-18-review.md).** For the 51 symbols at effective dimension ≤25, changing the five-ion coordinate shifts the pooled exponent from 0.533 to 0.548. Separate intercepts per ion count give 0.208 and 0.209. Equal weighting of distinct settings gives 0.171 for the original coordinate. Compare the [fit](../experiments/fig4_scaling.py), [review script](../experiments/fig4_review.py) and [within-count plot](../results/review/fig4.png).

## Spin and modes

**Exploratory simulation.** In [Compare revival](../explorer/index.html), the two-ion spin projections at 2.95 and 3.00 bare Rabi periods nearly coincide. The simulated peak lies between them. The [digitised numerical curve](../explorer/FIGURE.md) is rising at both times. All network values depend on the assumed joint state and basis.

- [Concept](spin-mode-network.md) → [Network calculation](2026-12-18-network.md) → [Entanglement](2026-12-18-entanglement.md). Mode 2 leads by mutual information while mode 1 leads by logarithmic negativity at these two times. The spin versus all modes is a bipartition. The bounds on entanglement of formation overlap.
- [Scientific review](2026-12-19-review.md) → [Corrections](2026-12-19-explorer.md) → [Instrument guide](../explorer/README.md). Near 2.977 periods, the carrier and mode-2-only contributions to the spin-up rate almost cancel. Three-ion results at cutoff 6 are qualitative. Higher-cutoff [spot checks](../explorer/three-check.json) cover selected times only.

**Prespecified two-ion test · target missed.** Adding early spin–mode information to detuning and log effective dimension reduced the mean absolute error of later spin fluctuations by 0.000312 (1.13%) on 16 held-out cases. The required gain was 0.002. With early spin fluctuations and preparation imbalance already included, the error increased by 0.000022.

[Plan](2026-12-19-spin-plan.md) · [Frozen predictions](2026-12-19-spin-lock.md) · [Scores](2026-12-19-spin-result.md) · [Replay](../results/spin-prediction/README.md) · [Open question at 1.67 MHz](2026-12-19-spin-handoff.md)

## Spin relaxation

**[Does a 13-period trace miss a later decline?](2026-12-21-relax-results.md)** The [frozen ED study](2026-12-20-relax-plan.md) follows one to four ions at the same five detunings from +57 to +857 kHz. Each entry is the geometric mean of local spin SD divided by the stationary root-mean-square SD for the same sampling and window length. A value of one marks the reference scale. Individual stationary windows can fluctuate around it.

| Ions | Periods 1–5 | 9–13 | 21–25 | 33–37 | 45–49 | Continued decline |
|---|---:|---:|---:|---:|---:|---|
| 1 | 1.02 | 0.92 | 1.02 | 1.06 | 0.97 | Not met |
| 2 | 1.06 | 0.95 | 0.85 | 1.03 | 1.01 | Not met |
| 3 | 1.87 | 1.14 | 0.99 | 0.91 | 0.97 | Not met |
| 4 | 3.34 | 2.26 | 1.45 | 1.12 | 1.19 | Met |

At four ions the paired ratio is **0.643**. All seven windows from 21–25 to 45–49 qualify relative to 9–13, including the final rebound. The [score](../results/relax/score.json) gives the same verdict in all six frozen cases. Three ions already fall below the required 1.20 at periods 9–13.

**[Two prespecified supplements](2026-12-20-relax-amend.md)** test the interpretation. At four ions each SD over 9–13 exceeds its own late-time 97.5th percentile. Three of five are inside the central 95% by 21–25. Periods 33–37 are the first sampled window with all five inside, and they stay inside through 45–49. These ranges describe 400 late windows per setting. They cannot date equilibration. Raising the cutoff from 6 to 7 changes local SDs by at most 3.3% and preserves both verdicts. [Supplement table](../results/relax/supplement.json) · [Replay](../HANDOFF.md#spin-relaxation) · [Timing and numerical clarifications](../PROVENANCE.md#relaxation-record-check)

**Why the window matters.** Across two to four ions, the mean negative slope of log SD against log inverse initial purity rises from 0.18 to 0.33, 0.46 and 0.51 over successive 12-period windows, compared with 0.56 at infinity. This is consistent with the early transient flattening the trend. The four-ion mixed purity at 12 periods exceeds its limit by 0.82% at +57 kHz and 5.51% at +857 kHz. Moving a fixed-length window can change spin SD while leaving the purity of the time-averaged state unchanged.

## Low-signal calibration

**[Coverage and resolution answer different questions](2026-12-21-low-signal-results.md).** At four ions, 16 independent phase draws per batch and 1,000 batches per endpoint, the [prespecified positive-signal checks](2026-12-21-low-signal-plan.md) pass. At a deliberately imposed SD of 0.030 the variance interval contains the truth in 946 batches over periods 45–49. Its lower endpoint is positive in 844. Physical declines are detected in 931 batches over 21–25 and 996 over 45–49, each relative to 9–13. The two-ion synthetic null gives 24 and 18 false declines.

**The zero boundary misses its target.** At zero signal over 45–49, 990 intervals contain zero and ten lie wholly below zero. None lies wholly above it in that window. Across the five checked late windows, seven batches have a positive lower endpoint somewhere. Those windows share draws. These are pointwise intervals, and the five-ion case has no ED calibration.

[Full score](../results/low_signal/calibration/score.json) · [Independent replay](../experiments/low_signal/audit.py) · [Boundary counts](../experiments/low_signal/check_windows.py) · [Record check](../PROVENANCE.md#low-signal-record-check)

**Next study · [Five ions through period 49](2026-12-21-five-plan.md).** The protocol is frozen and unscored. Its two paired changes compare 21–25 and 45–49 with 9–13 using 64 trajectories per detuning. The 16-draw controls share phases on common occupations and separate the change of dynamics from the change of support. The same paths give the 12-period mixed dimension and gain. [Paused before sampling · compute options and calibration gap](2026-12-21-five-handoff.md) · [Execution guide](../HANDOFF.md#five-ion-execution)

## Observation windows

**Changing preparation at fixed detuning.** The [two-factor forecast](2026-12-20-prep-plan.md) lost to the fitted preparation baseline at infinity and at 12 periods. Compare the [30 matched pairs](../results/fig4prep/transfer.png) with the ten separate mode swaps in the [results](2026-12-20-prep-results.md). The [purity-only lock](2026-12-20-prep-lock.md) preceded the spin readout.

**Before extrapolating to five ions**, read the [forecast amendment](2026-12-20-prep-amend.md). The two cap-96 spin traces give a 12-period SD near 0.123 at resonance. The seven predictions concern other detunings. The original 0.06282 is a conditional model output. There is no replacement SD estimate. [Trace replay](../experiments/fig4prep/five_check.py) · [Numerical comparison](../results/fig4prep/five_check.json)

**Mixed or component dimension?** [Twenty held-out detunings](2026-12-20-mix-results.md) separate a predictive advantage for the mixed dimension from a common scaling exponent. Compare the [forecast plot](../results/fig4fresh/forecasts.png) with interpolation before interpreting the slopes. The same note covers the mixed return benchmark and four-ion preparation bounds. [Protocol](2026-12-20-mix-plan.md) · [Prediction lock](2026-12-20-mix-lock.md) · [Independent replay](../experiments/fig4fresh/independent.py)

**Fig. 4(b) · Multiple ions.** In a [prespecified study](2026-12-20-fig4-time-plan.md) with 27 settings at one to three ions, shortening the window to periods 1–13 changes the within-count exponent by +0.06231. The pooled change has the opposite sign. Neither time-matched dimension beats all controls. The nine additional four-ion settings miss both dimension cutoff criteria. [Findings and diagnostics](2026-12-20-fig4-time.md) · [Scores](../results/fig4time/score.json) · [Independent check](../experiments/fig4time/verify_fig4.py)

**Four-ion returns · Cutoff sensitivity.** The [frozen protocol](2026-12-20-fig4-return-plan.md) tested cutoffs 7 and 8 against 5 and 6. Only the six-period component dimension at +0.50 MHz passed both new increments. At 12 periods the dynamics and preparation changes partially cancel for the component definition. The enlarged initial ensemble dominates the mixed-state change. [Results and figures](2026-12-20-fig4-return.md) · [Dimensions and flags](../results/fig4return/dimensions.csv) · [Independent replay](../experiments/fig4return/verify_return.py)

**Single-ion series.** The following studies follow one noiseless ion. A reversal means that the sample standard deviation of spin projection at +0.70 MHz exceeds its resonant value by more than 0.001. Starts can overlap and share the same trajectory. Counts describe the chosen windows. The 3,072-period comparison is finite.

1. **Window length.** In the first 12 periods, the fluctuation differs from its long-window value by −4.38% at resonance, +7.28% at +0.70 MHz and −17.28% at +1.40 MHz. [Plan](2026-12-18-windows-plan.md) · [Result](2026-12-18-windows.md) · [Replay](../experiments/windows.py) · [180 cases](../results/windows/run.json)
2. **Paired starts.** The ordering reverses in 87 of 256 disjoint 12-period windows. At 48 periods, the disjoint set yields zero reversals and the sliding grid yields three. [Plan](2026-12-18-paired-plan.md) · [Result](2026-12-18-paired.md) · [Replay](../experiments/paired.py) · [Sliding check](../results/paired/followup.json)
3. **Beat analysis.** Lengthening the window from 12 to 48 periods attenuates the 28.84 kHz contribution by a factor of 12.45. The 12.08 kHz term becomes dominant. [Plan](2026-12-18-spectral-plan.md) · [Result](2026-12-18-spectral.md) · [Replay](../experiments/spectral_study.py) · [Independent check](../results/spectral/check.json)
4. **Three-beat prediction · spread target met.** At 24, 36, 60 and 72 periods the mean absolute relative error in spread is 2.63% versus 28.29% for the inverse-length baseline. The separate reversal predictor misses the one positive 60-period start on this grid. [Plan](2026-12-18-forecast-plan.md) · [Frozen predictions](2026-12-18-forecast-lock.md) · [Result](2026-12-18-forecast.md) · [Scoring](../experiments/forecast_score.py)
5. **Start phase.** For 60-period windows, integer starts catch just one of seven reversal intervals. At 72 periods the numerical bound excludes reversals between starts in this block. [Plan](2026-12-18-phase-plan.md) · [Result](2026-12-18-phase.md) · [Replay](../experiments/phase.py) · [Exploratory offsets](../results/phase/shifts.json)
6. **Retrospective diagnosis.** The three fixed beats cannot change the predicted sign. Removing the 29.29 kHz term from the full detuned variance leaves 49 of 190 positive starts. Both detunings contribute. [Missed reversals](2026-12-18-reversal.md) · [Variance residuals](2026-12-18-residual.md) · [Substitution](../experiments/reversal.py) · [Grid check](../experiments/residual_grid.py)
7. **Later block · recall target missed.** On periods [3073, 6145), the frozen 32-line model at each detuning finds all five 60-period reversal intervals, with 162 of 182 positive starts and three false alarms. Recall is 89.01% versus 90% required. The secondary 64-line model matches every label. No events at 72 periods means sensitivity there is unknown. [Plan](2026-12-18-transfer-plan.md) · [Frozen predictions](2026-12-18-transfer-lock.md) · [Result](2026-12-18-transfer.md) · [Scoring](../experiments/transfer_score.py) · [Audit](../results/transfer/audit.json)

## Solver studies

The [benchmark harness](../bench/harness.py) compares deterministic and sampled matrix-free propagation with dense ED at fixed physics. The [deterministic solver](../numerics/clos_mf.py) sums only Fock components with probability above 10⁻⁶ in this benchmark. In the [recorded runs](../bench/results.md) through dimension 242, the largest absolute deviation for `mf_exact` is 5.43 × 10⁻⁶. Dense ED is faster here. The [initial ideas](brainstorm-1218.md) and [scratch calculations](first-results-1218.md) also cover [basis participation](../experiments/a2_participation.py) and [quantum speed limits](../experiments/b1_qsl.py). The speed-limit script records a survival probability below 0.05. Establishing orthogonality would require a zero.

### Solver results under review

Use the receipt revision for a signed replay. The [path amendment](../bench/methods/CAP96.md) identifies both cap-96 pairs and their consumers in this checkout.

- **Matrix-free propagation.** Read the [methods note](2026-12-19-methods.md) and [PR #20](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/20) together with the [follow-up audit](2026-12-19-mps.md). Exact thermal ensembles at one to three ions agree closely with ED. The larger Chebyshev estimates carry phase-sampling uncertainty. The normalised square-root coordinate matches 31 of 31 printed Table II entries at two decimals, including repeats. This tests the displayed population convention only.
- **Four and five ions.** After the [convergence study](2026-12-19-mps-convergence.md), both the [spin reference](2026-12-19-mps-96.md) and the [purified MPS study](2026-12-19-mps-cap96.md) find that increasing the bond cap from 64 to 96 at a step of 0.05 periods changes the traces by about 0.0016 for each ion count. Both exceed 0.001. These increments cannot bound the remaining error. At 6.7 periods, [16 fresh phase trajectories](2026-12-19-phases.md) reduce the five-ion gap from +0.03843 to +0.01349. Shared bias remains possible.
- **Cost.** The [timing comparison](2026-12-19-ed-mps.md) measures 1.37× and 5.78× dense-to-MPS time ratios for four and five ions in small boxes. These are single runs at unequal accuracy.
- **Julia tree evolution.** Under the [benchmark plan](2026-12-19-spin-benchmark-plan.md), [one ion](2026-12-19-spin-one.md) and [two ions](2026-12-19-spin-multi.md) pass at 0 and ±0.700 MHz. At three ions and resonance the maximum ED discrepancy is 0.002558 over 13 periods, below 0.003. Rank and step changes exceed 0.001. Grouping modes 2 and 3 gives 0.000714 in one diagnostic and still needs independent refinements. The benchmark stopped before any four- or five-ion tree run.

## Verification

The [README](../README.md#replay-locally) gives short commands. The [provenance record](../PROVENANCE.md) explains the restricted source, [public manifest](../tools/numerics.sha256) and DFN trust anchor. The [handoff](../HANDOFF.md) links to the earlier checkpoint and the outstanding tests.

Use `python -I tools/verify_fig2_note.py` for the one-ion Fig. 2 archive. For a later note, use its stem, for example `python -I tools/verify_notes.py 2026-12-18-transfer`. A DFN receipt authenticates existence of a digest by issuance. It cannot certify the numerical interpretation.

Some manifests include earlier versions of the explorer or README. Use a full clone and a detached worktree at the recorded revision. This example verifies the 19 December explorer without disturbing the current checkout.

```sh
work=$(mktemp -d)
git worktree add --detach "$work/check" f7907adad74d
python -I "$work/check/tools/verify_notes.py" 2026-12-19-explorer
git worktree remove "$work/check"
```
