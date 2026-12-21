# Can 16 phase draws resolve late spin fluctuations?

21 December 2026 · Prospective calibration for human review · [Starting revision](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/f791c71dab03) · [Earlier design](../experiments/relax/coverage.md) · [Driver](../experiments/low_signal/run.py)

**Question.** When the spin signal weakens, how often does a nominal 95% interval contain the exact local variance or the exact change between two windows? Compare the same phase draws with the known mixed purity. The primary spin test uses four ions. A separate two-ion control measures false declarations of decline.

The Hamiltonians and ED targets are known. The prospective observations are the errors and coverage from new independent phase batches. Freeze this note, executable code and inputs with DFN before generating any such batch. Five-ion execution requires a later decision.

## Prior evidence

- The [relaxation study](2026-12-21-relax-results.md) and [record check](../PROVENANCE.md#relaxation-record-check) informed this design. We know the full deterministic grid, stationary scatter and cutoff comparisons. All four-ion windows from 33–37 onward lie inside the respective sampled central ranges. The SD at +857 kHz over 33–37 is about 0.028. These are calibration cases selected with knowledge of the answers.
- Both archived five-ion phase ensembles at resonance (seeds 7 and 8, 16 draws each), their means and all windows through period 13 have already been inspected. The [archive replay](../experiments/low_signal/pilot.py) uses the [two cap-96 traces](../bench/methods/CAP96.md) as comparators. None of these trajectories enters calibration. There is no exact five-ion truth here.
- The [pilot record](../results/low_signal/pilot.json) includes raw and box-normalised values. The table uses box-normalised spin, 10 intervals per period, units of 10⁻³ in variance and jackknife standard errors over whole draws.

| Periods | First cap-96 MPS | Seed 7 | Seed 8 |
|---|---:|---:|---:|
| 1–5 | 21.30 | 22.98 ± 1.37 | 21.43 ± 1.17 |
| 5–9 | 12.58 | 12.81 ± 0.39 | 12.59 ± 0.58 |
| 9–13 | 11.81 | 11.88 ± 0.57 | 11.97 ± 0.82 |

The plug-in excess over the cross-draw estimate is about 0.8–1.0% here. For a true SD of 0.03 the variance is only 0.0009. The excess depends on the **temporally centred** noise and its covariance. Pointwise noise alone cannot predict it.

## Fixed cohorts

Use the [Table III model](../bench/methods/propagators.py), end ion, spin up, projected displacement, coupling scale 0.54, positive detuning, real gauge and **all** spin-up Fock states with the original product weights. No renormalisation or probability pruning. Cutoffs are inclusive per mode.

| Cohort | Ions | Cutoff | Detunings (kHz) | Independent batches per setting | Draws per batch |
|---|---:|---:|---|---:|---:|
| Physical spin and matched purity | 4 | 6 | +57, +257, +457, +657, +857 | 200 | 16 |
| Physical spin, null and matched purity | 2 | 22 | same five | 200 | 16 |
| Purity calibration | 2 | 22 | +700 | 2,000 | 64 |
| Purity calibration | 3 | 12 | +700 | 2,000 | 64 |

The two +700 kHz cohorts retain the earlier purity design with nested prefixes 8, 16, 32, 64. The ten joint cells concentrate the propagation budget on late spin measurements. Four ions at cutoff 8 remain a separate large-box study. The present comparison against PR #27 requires the same cutoff 6 as its primary traces.

Use independent NumPy PCG64 streams with entropy `[20261221, N, kHz, batch, role]`, zero-based batch, role 0 for the propagated vector and 1 for the independent overlap partner. For each draw, generate angles uniformly on [0, 2π) in C-order over the Fock lattice, with the draw index outermost. Reuse each vector at **every** time, across observables, across prefix lengths and in the derived controls. Never reuse a batch between physical settings. One propagated phase vector with its independent partner is one draw. Shared endpoints, windows, prefixes and stress cases supply no extra independent replicates.

## Spin targets and controls

Use the archived [high-box traces](../results/relax/runs/) as the ensemble means μ. Take every second sample of the 40-interval grid. Measure windows [a,a+4] for **a = 9, 21, 33, 37, 41, 45** in drive periods. Include both endpoints (81 samples, divisor 80). Vₐ is the temporal sample variance of μ. Dₐ = Vₐ − V₉ is the paired change in variance. The end point is period 49. The reference is the exact sampled signal of the specified box.

[Spin code](../experiments/low_signal/spin.py) keeps the original trajectories for both counts. In the following separate, synthetic controls, subtract the exact ensemble waveform of each window from every draw and add the specified replacement. This preserves the random deviations and their cross-window covariance. Each replacement applies within its own window. Two adjacent synthetic windows can assign a different deterministic signal to the shared endpoint. They test the estimator and do not describe an alternative physical evolution.

- **Two-ion exact null.** Add the window-9 waveform to every window. Every true D is zero. In the unmodified two-ion data D₂₁ is negative at four of the five detunings, even though the earlier decline criterion failed. Calling those four true changes false positives would miscalibrate the test.
- **Four-ion weak signal.** Leave 9–13 unchanged. In each later window centre the exact waveform and rescale it to SD 0.030. The true later variance is 0.0009.
- **Four-ion boundary.** Leave 9–13 unchanged and use zero signal in each later window. Preserve signed variance estimates. This tests the degenerate limit of the estimator separately.

For m = 16 trajectories and L = 81 times let cᵣ denote a trajectory centred over its own window. Use all ordered pairs of distinct draws.

$$
\widehat V=\frac{\|\sum_r c_r\|^2-\sum_r\|c_r\|^2}{m(m-1)(L-1)}.
$$

Record the temporal variance of the sample mean as a plug-in comparator. For each statistic θ (V or D), delete trajectory r simultaneously from all windows and recompute θ. Use the paired jackknife standard error and a two-sided Student interval.

$$
s_J^2=\frac{m-1}{m}\sum_r(\widehat\theta_{(-r)}-\overline{\theta}_{(-)})^2,\qquad
I=\widehat\theta\pm t_{m-1,0.975}s_J.
$$

A decline requires the **upper endpoint below zero** for D. Its nominal one-tail probability under the null is 2.5%. Record all intervals including zero-width and negative ones. Report unresolved SD when the variance interval contains zero or lies below it. Never clip a variance before scoring.

## Purity and propagation

[Propagation](../experiments/low_signal/dynamics.py) uses the same u on every lag. For raw diagonal spin-up weights W, independent unit-phase vectors u,v and up-to-up propagator U, form z = √W u and y = √W v. Compare X = |y†Uz|² with Y = (Uz)†W(Uz) at one propagated vector each. The two estimators are paired. Dense contractions accelerate the calibration and do not measure production timing.

Integrate each draw over lags 0 to 12 with the triangular weight 2(1−τ/12)/12 by composite Simpson at 20 and 40 intervals per period. The [operator code](../experiments/low_signal/operators.py) constructs K such that integrated Y = u†Ku. The exact mean is Tr K and the exact single-draw variance is the sum of squared off-diagonal moduli. Keep the imaginary part of the forward kernel. Compute the continuous operator and both exact grid operators. Evaluate X from the independent spectral amplitudes. Recheck continuous purity against PR #27 for the joint cells and a separate sinc-squared sum for the two purity cells. Require relative agreement within 10⁻⁹ and maximum absolute spin error within 10⁻⁹ on the archived windows.

For the first draw of batch 0 in **every** cell, independently propagate the same input with the matrix-free Chebyshev recurrence at tolerance 10⁻¹⁴. Use 40 intervals per period to 12 and 20 thereafter to 49. Check norm-squared drift, local spin samples, both lag traces and both grid integrals. Require errors ≤10⁻⁸, absolute for norm and spin, relative to Tr W² for overlaps and integrals. Stop on technical failure. A single matched trajectory checks implementation only.

The [purity scorer](../experiments/low_signal/purity.py) uses the sample SD across integrated draws divided by √m with the same Student convention. Compare the Y interval also with a normal interval using the exact population variance. Score against both the grid mean and continuous ED. Invert the **batch mean** only. Report raw inverse purity and gain G = Tr W² / Q, with bias measured across batches. For positive intervals reverse the reciprocal endpoints, with infinite upper limit for a nonpositive lower endpoint. Record the unbounded fraction.

## Decision rule

These are practical calibration criteria for this grid. They are pointwise across windows and correlated across tests. They do not provide simultaneous coverage or a test of a physical relaxation mechanism.

1. **Four ions.** Require 93–97% inclusive coverage for each physical D₂₁, D₄₅ and V₄₅, and for weak-signal D₄₅ and V₄₅. Pool 200 independent batches at each of five detunings with equal weight, separately for each endpoint.
2. **Two-ion null.** Require the same coverage for D₂₁ and D₄₅ and an upper-negative fraction ≤5% for each. The latter is a safety limit above the nominal 2.5%.
3. **Mixed purity.** For each +700 kHz cohort, require 93–97% Student coverage at m = 16 for Y at rate 40 against both exact targets, relative quadrature error ≤10⁻⁴ and absolute relative bias of inverse batch-mean purity ≤1% against the continuous inverse. X, the known-variance comparator, rate 20, other draw counts and the joint-cell purity scores are diagnostics.
4. **Boundary.** Separately require 93–97% coverage at zero V₄₅ and ≤5% positive lower endpoints. The first-order jackknife may misstate uncertainty here. A failure limits use at the boundary even if the positive-signal checks pass.

Only the conjunction of 1–3 passes the positive-signal benchmark. Report the boundary verdict alongside it. No substitution of another window, estimator, cutoff or prefix after observing outcomes. If any cell is missing or invalid the benchmark has no verdict.

Report by detuning and pooled for spin, with bias, RMSE, plug-in bias, mean width, sign, zero-inclusion and coverage counts. For equally sized independent strata use the square root of the sum of p(1−p)/(B−1) divided by the number of strata, where p is each observed fraction and B its batch count. At 95% coverage the pooled Monte Carlo SE is about 0.69 percentage points. For purity report Wilson intervals by cell, bias, RMSE, widths, observed and exact Y variability and inversion diagnostics. A pooled pass can mask detuning dependence.

## Execution after receipt

Use a full Git checkout with Python 3.12 or 3.13, NumPy, SciPy, Git and OpenSSL 3. Start with one process and one BLAS thread. The four-ion projections alone require roughly 360 trillion floating-point operations over the five cells, excluding purity and setup. Budget 6 GiB per active process and 200 MiB of output space. The sequential driver checkpoints ten disjoint parts per cell and resumes completed parts. Separate processes may own distinct cells. Never run two writers for the same cell. Limit parallelism to available memory and at most eight CPU cores. The planning budget is 24 CPU-hours. Record actual costs and any overrun. No early decision from partial results.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/low_signal
python -I tools/verify_notes.py 2026-12-21-low-signal-plan
python -I "$p/pilot.py" | cmp - results/low_signal/pilot.json
for t in "$p"/test_*.py; do python -I "$t" || exit 1; done
out=results/low_signal/calibration
python -I "$p/run.py" all "$out"
python -I "$p/run.py" score "$out" > "$out/replay.json"
```

For a single cell use `python -I "$p/run.py" cell "$out" 4 857`. The [driver](../experiments/low_signal/run.py) verifies the signed manifest before execution. Store the complete part files with their score and hashes, including failures. Each spin row gives [truth, estimate, jackknife SE, plug-in] in raw variance units. Each purity block holds X20, X40, Y20 and Y40 in that order. Batch IDs start at zero. Retain the timing and software metadata. Reproduce the score numerically, allowing floating-point roundoff. Record any interrupted part or technical retry at identical settings. Stamp the result note separately.

## Consequence for five ions

The driver has no five-ion cell. The [seven detunings and gain envelopes](2026-12-20-prep-amend.md) stay unchanged. Before that study, lock the production boxes, draw count, resources and all four-period windows through 49. Treat 21–25 and 45–49 versus 9–13 as paired variance contrasts. There is no five-ion stationary reference. The archive's eight-worker, spin-only timing extrapolates to 14.54 minutes per setting at rate 10 or about 19.59 minutes at rate 20 if cost per Chebyshev term is constant. These estimates omit overlap, denser lag sampling and additional boxes.

Use **common phases across boxes** for each physical occupation tuple, draw and role. Freeze the union lattice in mode order first, then slice the same phase array on shared support with `common_phases`. Compare the old support in both dynamics boxes before adding the larger preparation. Delete the same draw on both sides when computing the uncertainty of a box difference. Measure the cancellation. Its size is unknown.

## Bound files

```sha256
be7b0106dd2ddb4c0e89047128e1caea995be4ff6ef647bd2e248447a87c9178  bench/methods/cap96_records.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
17a98cdbe49b2c11ab392d183561c1efe5380c4c58cce78ccd45e01cfdd4fbca  bench/methods/replay_phases.py
a14791a0ffd885bb6827f8f09a2d1ef372ba97eab13c9e6fbd2ef3752baab357  bench/methods/results/mps/n5_96_2.json
6a162821f614f7fb21b081afc8f6a4187ea888dad1c3064a25fd3b9e0d326cdd  bench/methods/results/mps/phase-audit/n5_96_2.json
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
57ca0ec9c7e50c360fa484265a6c7ec5c367d1fcbfa5dff65974a44792d1d406  bench/methods/results/phases/n5_s7.json
f5fd993ed92b2c54c934caa830865ec60f02b15b86d4e26168a6b6e67178b377  bench/methods/results/phases/n5_s8.json
230aa9d0553da225a5d0029614e3bf2d6dab7d3b6cffda0c560346b9ffb6c4c6  experiments/fig4time/fig4_ed.py
e26d8bf7985ecf24b63a257869d3f648a9f803d9250d04745e4fdeac0f3b090c  experiments/low_signal/dynamics.py
1ecb1f99d2462b67c9637b86f0bfc0fe48be4d7185baeb0ab411ac1f39210ae6  experiments/low_signal/operators.py
85db63a409340c7685bdc395b56e95589bcd16974a22c35df891c2d0001cadab  experiments/low_signal/pilot.py
71d156c2bd660364845cef886182c72068c2eec8c8e57098daa2f5d1e5eeeaeb  experiments/low_signal/purity.py
70b4cc10283a7bcbbee596beb9fba52d3bcf8098d2eec25b0582014a0bd56917  experiments/low_signal/run.py
9390d92fcd246d728f834646c68b4218f4f6adea5f76fe2efcad675643fd28c8  experiments/low_signal/spin.py
384475d1e10abfe20e33ad090c15b2e3b1717135ff14dc1e04a0949f80428ad1  experiments/low_signal/test_operators.py
639678d27d79d12abc4f10da024379ff091f5558a7dc68847529cd405a459962  experiments/low_signal/test_purity.py
92b03f012958206c111eaca0fb0aaff97cc505de374755d32c900c68532afd26  experiments/low_signal/test_study.py
b83e224cd0c2763220209bfcb0ae50496aa473e1856032abb0044557eb5b1ff6  experiments/relax/coverage.md
59099405de98c70ea8d6e603c6f86b3b549320708090b9843efc22eb8d133dbb  notes/2026-12-19-mps-96.md
7b11c1343b3e236d490140dd9414c384356cfce4027550f3e738b93f84563f1e  notes/2026-12-19-phases.md
c67a32cdd0354d9150862a6e1e2ac9d5bcdbb0373bcbfb37d70f85298e2d090a  notes/2026-12-20-prep-amend.md
24dc59351d472dc8ac27a73b2bf24ed5c02bb5d333710b932053845fc4816d72  notes/2026-12-21-relax-results.md
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
8003c98019956416596d2c5bcc438a1621f401827adcd1dfc5d0ad9bfaeaf3ce  results/low_signal/pilot.json
5156f056b71e9f3416c41531f60822d20ece96609716d99d92cf48a4d864b670  results/relax/runs/n2_257.json
a97f7bde513d4af7fb6fed0251033591a54ff09c390e7041b29d585830c6c5df  results/relax/runs/n2_457.json
47b0163aec29a7e3bbf679e35af4307ec9f0416e76988c4e96e5bf4573fce7d6  results/relax/runs/n2_57.json
2d2929f3a1efc0807c531ddd39e284c7a90b0e389bd5a6300c00eaa1c9ac36ed  results/relax/runs/n2_657.json
ff35a397bdc042031effbd62f44105b2a9d8e14f6d4941802b5dbe57b8e2f84f  results/relax/runs/n2_857.json
e6a6bdf942fefe966a4fc1f87ef4109c7edcb06e077c42575984f8248cfb0c48  results/relax/runs/n4_257.json
1e00e9489b1b2fc3570a8263e5004268ed351c118e11bc1811954eb03fec25a3  results/relax/runs/n4_457.json
2b531c8531f2bd5365a044257fef6a522c083af48c046f14b18ff54c1bbe03e6  results/relax/runs/n4_57.json
62df3ef4020de37106554319f835de0cb7f8f580b5bf137da6bfcf1e289268d5  results/relax/runs/n4_657.json
d062acee6f2ff6e416de7bd1a239bfe9ba8d696c62795b3fece6af802f39391f  results/relax/runs/n4_857.json
38058cccd6e3689b3b83667505f66b66e73f6ab42fb913f9fb558681ff8b1223  results/relax/score.json
24faa648400fea8560ccb8752110f787c75f2e132545f63412ec5fbf06d89338  tools/verify_notes.py
```
