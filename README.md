# clos-prl-2016-sandbox

**Public review site: [uwarring82.github.io/clos-prl-2016-sandbox](https://uwarring82.github.io/clos-prl-2016-sandbox/)** · the [spin–mode explorer](https://uwarring82.github.io/clos-prl-2016-sandbox/explorer/) and every lab note, rebuilt from `main` on each push by [`tools/build_pages.py`](tools/build_pages.py). Comments are welcome as GitHub issues.

[Research handoff](HANDOFF.md) · [Two-detuning test](notes/2026-12-18-transfer.md) · [Variance residuals](notes/2026-12-18-residual.md) · [Missed reversals](notes/2026-12-18-reversal.md) · [Start-phase scan](notes/2026-12-18-phase.md) · [Three-beat forecast](notes/2026-12-18-forecast.md) · [Spectral analysis](notes/2026-12-18-spectral.md) · [Paired windows](notes/2026-12-18-paired.md)

[Figure 4 population audit](notes/2026-12-18-population.md) · [Figure 4 scaling](notes/2026-12-18-scaling.md) · [Independent review](notes/2026-12-18-review.md)

Sandbox for trying angles on the spin-boson numerics behind Clos et al., Phys. Rev. Lett. 117, 170401 (2016), DOI 10.1103/PhysRevLett.117.170401:
effective dimensionality and network views of the dynamics, quantum speed limits, and benchmarks of faster solvers against dense exact diagonalisation.
Small, readable notebooks and scripts; every result carries a provenance line (commit, parameters, run time).

## Interactive spin–mode explorer

[Download the standalone instrument](explorer/index.html) with the GitHub
download button, then open the saved HTML in a browser. Start with **Compare
revival** in the two-ion preset. At 2.95 and 3.00 periods the simulated spin
projections nearly coincide. The digitized numerical curve from Fig. 2(a)
is still rising at both times. All network values come from the simulation.

- Compare **Correlations** and **Entanglement**. Mode 2 leads by total
  mutual information while mode 1 leads by logarithmic negativity in the
  bare spin–Fock partition. The spin versus all modes is a bipartition.
- Switch to **Currents**. Near the simulated peak at 2.977 periods, the
  carrier and transitions changing only mode 2 almost cancel. The arrows
  represent contributions to spin-up probability.
- Treat the three-ion browser model at cutoff 6 as qualitative. Weak links
  and currents are sensitive to truncation. MI spoke counts measure
  evenness. Their value as predictors of equilibration remains open.

[Guide and export conventions](explorer/README.md) ·
[Review of the original branch](notes/2026-12-19-review.md) ·
[Corrections and verification](notes/2026-12-19-explorer.md) ·
[Independent review files](review/2026-12-19-independent/README.md)

## Four- and five-ion dynamics

[DFN-stamped research note](notes/2026-12-19-mps.md) ·
[Trace and residual plot](bench/methods/results/mps/comparison.png) ·
[MPS solver](bench/methods/mps.py) · [Run records](bench/methods/results/mps/)

The purified matrix-product state (MPS) agrees with matched individual Fock
trajectories within 0.000008 at three checkpoints per chain. Thermal
convergence remains open. Raising the bond cap per spin component from
32 to 40 changes the thermal spin trace by up to 0.0062 for four ions
and 0.0079 for five. The next check should increase the cap at both
0.1 and 0.05 bare periods per step while keeping the oscillator cutoffs fixed.

[DFN-stamped convergence follow-up](notes/2026-12-19-mps-convergence.md) ·
[Receipt and verification](PROVENANCE.md#convergence-timestamp) ·
[Change plot](bench/methods/results/mps/convergence.png): at cap 64 the
small boxes agree with dense ED within 0.0017 (four ions) and 0.0008
(five), and halving the step changes the large-box traces by at most 0.0010.
The cap increment from 48 to 64 still moves them by 0.002–0.003 after
9 periods, below 5 × 10⁻⁴ before 6.5.

[MPS at cap 96](notes/2026-12-19-mps-96.md) ·
[Cap changes and sampling uncertainty](bench/spin/reference/cap96.png) ·
[Comparison data](bench/spin/reference/cap96.json)

The large-box step of 0.05 periods gives changes below 0.00032 through
6.5 periods when raising the cap from 64 to 96. Late changes reach 0.00158
and 0.00156 for four and five ions. Both exceed the 0.001 refinement limit.

[One-ion benchmark results](notes/2026-12-19-spin-one.md) ·
[Traces and residuals](bench/spin/results/stage0/signed.png) ·
[Native archive and measurements](bench/spin/results/stage0/native.png) ·
[Code and records](bench/spin/README.md)

Julia tree TDVP agreed with dense ED within 1.37 × 10⁻⁶ at all three
detunings. NIBA failed at every detuning. Full-memory TEMPO and PT-TEMPO
ran out of their assigned memory before the full trace was available.
The measurement residual remained about 0.160 RMS for the nominal model.

[Julia tree benchmark through three ions](notes/2026-12-19-spin-multi.md) ·
[Two-ion sign comparison](bench/spin/tree/paired2.png) ·
[Three-ion sensitivity checks](bench/spin/tree/controls3.png)

Two ions passed at all three detunings. The three-ion primary tree gave
a maximum error of 0.00256 at cap 64. Its change from 48 exceeded 0.001
in both the original sweep and a same-host replay. Grouping modes 2
and 3 together reduced the peak error to 0.000714 in a single diagnostic.
The three-ion test remains unresolved. No candidate advanced to four ions.

[Spin benchmark plan](notes/2026-12-19-spin-benchmark-plan.md) ·
[DFN receipt and verification](PROVENANCE.md#spin-benchmark-protocol-freeze)

The one-ion study includes the full numerical archive and measured trace
at zero detuning. The ±0.700 MHz tests for one and two ions used
separate dense references. The tree implementation uses Julia
with MPSDynamics.jl. The earlier ±0.500 MHz mapping check remains available.

The follow-up also qualifies the [original benchmarks](notes/2026-12-19-methods.md).
For the same draws at the two flagged times, the fifth-mode window changes
the mean by less than 2 × 10⁻⁹. Sampling explains the large discrepancy in
this comparison. The normalized square-root coordinate reproduces every
printed population in Table II, while the historical time-evolution
weights remain unidentified. The six-ion projection is about 12 hours
with all modes retained. The 3-hour estimate assumes two spectator windows.

## Repository layout

- [Beyond three ions](notes/2026-12-19-methods.md) · Matrix-free Chebyshev propagation with thermal sampling for the five-ion Fig. 2(a) setting (411,840 dimensions, 48 min on two cores). Read with the [independent checks and corrections](notes/2026-12-19-mps.md).
- `numerics/`: pinned copy of the reproduction code (see PROVENANCE.md). Accuracy reference for benchmarks: dense ED, not the paper.
- [Frozen two-ion prediction](notes/2026-12-19-spin-result.md) · Adding the early information ratio reduced held-out error by 1.13%, below the prespecified threshold. [Plan](notes/2026-12-19-spin-plan.md) · [Forecasts](notes/2026-12-19-spin-lock.md) · [Handoff](notes/2026-12-19-spin-handoff.md)
- [Spin–mode correlation network](notes/spin-mode-network.md) · A thought experiment on what a time-dependent graph can reveal during a spin revival.
- `notes/`: plans and brainstorms. `experiments/`, `bench/`: new work.
- Source project: "clos-prl-2016" on the University of Freiburg GitLab (sign-in required).

Code: MIT. Text and figures: CC BY 4.0 (see LICENSE and LICENSE-text). Cite via CITATION.cff. AI assistance is stated in PROVENANCE.md.

## Replay the one-ion Fig. 2 archive

The [lab note](notes/2026-12-18-fig2-archive.md) records a match to all 201
archived numerical points. The pinned solver retains its original RMS of
0.09466. A separate finite calculation gives RMS below 10⁻¹³ at cutoff 10.
The filename and supplemental Table II indicate 20. The published run
remains unidentified. See [issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1).

Run from a checkout with NumPy and SciPy. Verification uses Python and
OpenSSL 3 offline. The test suite also needs Matplotlib and pytest.

```sh
python -I experiments/fig2_archive.py
python -I tools/verify_fig2_note.py
(cd numerics && python -m pytest -q)
```

[Run record](results/fig2_archive/2026-12-18.json) ·
[DFN timestamp and verification](PROVENANCE.md#dfn-timestamp)

## Compare with the authors’ figure paths

[Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3) ·
[Comparison PDF](results/figures/Clos-2016-figure-comparison.pdf) ·
[DFN-timestamped note](notes/2026-12-18-comparison.md) ·
[Analysis script](experiments/clos_figure_check.py)

Both one-ion curves in Fig. 2 favor a finite cutoff of 10 under the
inferred settings. The comparison uses the authors’ arXiv v2 artwork.
The original APS paths, sampling masks and readout conventions remain
open. See the note for the pinned PDF digest and reproduction procedure.

## Trace Figure 3 to its sources

The [Figure 3 lab note](notes/2026-12-18-fig3.md) separates three kinds
of evidence. The archived tables reproduce with cutoff 6 and the transient
included. The solid curves favor other settings, with a change at the
high-detuning end. The dashed curves agree at all 103 knots with a
separate archived microcanonical summary. Two of 58 Fig. 4 markers require
clarification of the selection rule. These results concern arXiv v2.

[Run records](results/fig3/) · [One-ion replay](experiments/fig3_provenance.py) ·
[Two and three ions](experiments/fig3_modes.py) · [Four ions](experiments/fig3_four.py) ·
[Final detunings](experiments/fig3_tail.py) · [Legacy tables](experiments/fig3_legacy_links.py) ·
[Selection check](experiments/fig4_selection.py)

```sh
python -I experiments/fig3_provenance.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3
```

The note gives the full commands and pinned external inputs for replaying
the graphical comparisons. The checks above run offline.

## Reconstruct the effective dimension in Fig. 4

The [DFN-timestamped lab note](notes/2026-12-18-deff.md) traces the
one-ion value of 2.857 to the historical fourth-order displacement.
The finite exponential at the same settings gives 2.90069. The
[replay](experiments/deff_history.py) matches all 1,096 July 17 rows
tested. The larger calculations remain open. The note links the earlier
MATLAB plotters and documents the search for the final figure sources.

[Comparison plot](results/deff/comparison.png) ·
[Run records](results/deff/) · [Plotting script](experiments/deff_plot.py) ·
[OneWorld investigation](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)

```sh
python -I experiments/deff_history.py
python -I tools/verify_notes.py 2026-12-18-deff
```

## Check the Figure 4 population coordinate

The [population audit](notes/2026-12-18-population.md) reproduces the
five-ion coordinate 0.642883 using normalized square roots of thermal
weights. The ordinary retained probability is 0.934525. The inferred
convention also matches all 79 horizontal positions in the authors’
Fig. 6. With that coordinate, the last two printed sweep values predict
65 of 82 Fig. 4 summary centers and half-widths within 10⁻⁶, including
all 29 four- and five-ion settings. The historical fitting code remains
unidentified.

[Five-ion comparison](results/population/population.png) ·
[All settings](results/population/fig4.json) ·
[Extrapolation test](experiments/fig4_population.py) ·
[Fig. 6 check](experiments/fig6_population.py) ·
[Fig. 1(c) control](experiments/fig1_population.py)

```sh
python -I tools/verify_notes.py 2026-12-18-population
python -I experiments/population_plot.py new-plot.png
```

## How much does the population convention affect Fig. 4(b)?

With the original 51 symbols at effective dimension up to 25, the
pooled power-law exponent changes from 0.533 to 0.548 when the five-ion
extrapolation uses ordinary thermal probabilities. A common slope with
a separate intercept per ion count gives exponents near 0.21 in both
cases. All points above 25 are five-ion observations. These are
descriptive checks of the authors’ arXiv v2 figure.

[DFN-stamped note](notes/2026-12-18-scaling.md) ·
[Scaling plot](results/scaling/scaling.png) ·
[58 symbols](results/scaling/fig4.json) ·
[July comparison](results/scaling/july.json)

```sh
python -I experiments/fig4_scaling.py
python -I tools/verify_notes.py 2026-12-18-scaling
```

## What does the slope at fixed ion count measure?

An [independent computational review](notes/2026-12-18-review.md)
recovered all 58 symbols from opposite bar tips. Of the original 51
symbols at effective dimension up to 25, only four come from five ions,
at two settings. The four-ion series supplies 64% of the within-count
variation in log effective dimension. Giving each distinct setting equal
weight changes the common within-count exponent from 0.208 to 0.171.

[Pooled and within-count plot](results/review/fig4.png) ·
[Review record](results/review/fig4.json) ·
[Reproduction](notes/2026-12-18-review.md#reproduction-and-limits)

## How much does the observation window matter?

In the noiseless one-ion model, the first 12 periods give a spin
fluctuation 4.38% below the 3,072-period value at zero detuning,
7.28% above at +0.70 MHz and 17.28% below at +1.40 MHz. The ordering
of the first two settings reverses with time. This exploratory
observation holds across all twelve cutoff and cadence combinations.
The long window is finite. The five-ion interpretation remains open.

[Protocol](notes/2026-12-18-windows-plan.md) ·
[Results and interpretation](notes/2026-12-18-windows.md) ·
[Plot](results/windows/comparison.png) ·
[All 180 cases](results/windows/run.json) ·
[Independent calculation](experiments/windows_check.py)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I experiments/windows.py > replay.json
python -I experiments/windows_check.py
python -I tools/verify_notes.py 2026-12-18-windows-plan 2026-12-18-windows
```

## How often does the short-window ordering reverse?

In the same one-ion model, 87 of 256 matched 12-period windows give
a larger spin fluctuation at +0.70 MHz than at zero detuning, opposite
to the 3,072-period ordering. A difference within ±0.001 counts as a
near-tie. At 48 periods none of 64 disjoint windows reverses. Sliding
the start by whole periods reveals three reversals among 3,025 starts.
These are descriptive counts over a finite trace.

[Protocol](notes/2026-12-18-paired-plan.md) ·
[Paired results](notes/2026-12-18-paired.md) ·
[Plot](results/paired/comparison.png) ·
[All primary pairs and controls](results/paired/run.json) ·
[Exploratory 48-period check](results/paired/followup.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I experiments/paired.py > replay.json
python -I experiments/paired_followup.py > followup.json
python -I tools/verify_notes.py 2026-12-18-paired-plan 2026-12-18-paired
```

## Why does the fluctuation ordering depend on observation time?

A 48-period window covers almost two cycles of the 28.84 kHz beat
that dominates the 12-period one-ion variance difference. Its amplitude
drops by a factor of 12.45. The 12.08 kHz beat becomes the largest.
Across 3,025 matched centers the spread of the variance difference
shrinks by a factor of 6.33 and reversals fall from 980 to three.
The five largest 48-period terms plus the constant contribution still
give the wrong sign at all three exceptional starts. This last check
is exploratory.

[Protocol](notes/2026-12-18-spectral-plan.md) ·
[Results and limits](notes/2026-12-18-spectral.md) ·
[Beat comparison](results/spectral/comparison.png) ·
[Run](results/spectral/run.json) ·
[Independent quadrature check](results/spectral/check.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I experiments/spectral_study.py > replay.json
python -I experiments/spectral_check.py
python -I experiments/spectral_plot.py replay.png
python -I tools/verify_notes.py 2026-12-18-spectral-plan 2026-12-18-spectral
```

## Can three beats predict the spread at other durations?

At 24, 36, 60 and 72 bare Rabi periods the three fixed beats predict
the spread of the one-ion variance difference across 3,001 matched
positions with 2.63% mean absolute relative error. The inverse-length
baseline gives 28.29%. The separate SD proxy misses the only 60-period
reversal on this grid. We recorded the numerical predictions before
scoring. The local scan around the miss was exploratory.

[Protocol](notes/2026-12-18-forecast-plan.md) ·
[Frozen predictions](notes/2026-12-18-forecast-lock.md) ·
[Results and limitations](notes/2026-12-18-forecast.md) ·
[Figure](results/forecast/comparison.png) ·
[Scores](results/forecast/scores.json) · [Local scan](results/forecast/miss.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-18-forecast-plan 2026-12-18-forecast-lock 2026-12-18-forecast
python -I experiments/forecast.py > predictions.json
python -I experiments/forecast_score.py > scores.json
python -I experiments/forecast_miss.py > miss.json
python -I experiments/forecast_plot.py replay.png
```

## Which reversals fall between whole-period starts?

At 60 periods, integer starts catch only one of seven reversal
intervals. Any fixed once-per-period grid catches at most three in
this noiseless one-ion model. At 72 periods the difference in spin
SD stays negative even between sampled start times, conditional on
the numerical bounds. In the exploratory shift check a start spacing
of 1/32 period catches all seven at every offset. The rate inside
each window remains fixed during this comparison.

[Protocol](notes/2026-12-18-phase-plan.md) ·
[Results and bounds](notes/2026-12-18-phase.md) ·
[Figure](results/phase/comparison.png) ·
[Planned scan](results/phase/run.json) ·
[Exploratory offsets](results/phase/shifts.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-18-phase-plan 2026-12-18-phase
python -I experiments/phase.py > replay.json
python -I experiments/phase_shift.py > shifts.json
python -I experiments/phase_plot.py replay.png
```

## Why does the three-beat proxy miss the reversals?

Even at their combined amplitude limit, the frozen beats keep the
predicted SD difference negative at 60 and 72 periods. At 60 periods
the full model reverses in seven intervals. Restoring only the
+0.70 MHz SD recovers part of one interval and produces 50 false
alarms at the primary setting. Restoring only the resonant SD recovers
none. This retrospective calculation uses the three numerical settings
with [frozen coefficients](results/forecast/predictions.json).

[Signed lab note](notes/2026-12-18-reversal.md) ·
[Figure](results/reversal/comparison.png) ·
[Substitution results](results/reversal/run.json) ·
[Independent calculation](results/reversal/check.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-18-reversal
python -I experiments/reversal.py > replay.json
python -I experiments/reversal_check.py > crosscheck.json
python -I experiments/reversal_plot.py replay.png
```

## Which omitted terms support the 60-period reversals?

The 29.29 kHz term at +0.70 MHz is the largest omitted product in
the detuned variance at the seven peaks. Subtracting it leaves 49
of 190 positive starts in two intervals on the primary grid. The
resonant beats favor all seven peaks and oppose the strongest false
alarm. Even six perfectly aligned detuned beats cannot reverse the
ordering with the resonant SD fixed. These are retrospective checks
of the noiseless one-ion model.

[Signed lab note](notes/2026-12-18-residual.md) ·
[Figure](results/residual/comparison.png) ·
[Variance budgets](results/residual/run.json) ·
[Grid subtraction](results/residual/grid.json) ·
[Independent calculation](results/residual/check.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-18-residual
python -I experiments/residual.py > replay.json
python -I experiments/residual_check.py > check.json
python -I experiments/residual_grid.py > grid.json
python -I experiments/residual_plot.py comparison.png
```

## Can a reduced spectrum predict reversals in a later block?

On bare Rabi periods [3073,6145), the frozen 32-line model at
resonance and +0.70 MHz found all five 60-period reversal intervals.
It identified 162 of 182 positive starts with three false alarms.
Recall of 89.01% fell two hits short of the required 90%. The secondary
64-line model matched all binary reversal labels. At 72 periods
the full simulation and all predictors gave zero reversals. These
are overlapping windows of the same noiseless one-ion trajectory.

[Protocol](notes/2026-12-18-transfer-plan.md) ·
[Frozen predictions](notes/2026-12-18-transfer-lock.md) ·
[Signed results](notes/2026-12-18-transfer.md) ·
[Figure](results/transfer/comparison.png) ·
[All scores](results/transfer/scores.json) ·
[Independent calculation](results/transfer/audit.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-18-transfer-plan 2026-12-18-transfer-lock 2026-12-18-transfer
python -I experiments/transfer_select.py > replay-selection.json
python -I experiments/transfer.py > replay-predictions.json
python -I experiments/transfer_score.py > replay-scores.json
python -I experiments/transfer_audit.py > replay-audit.json
python -I experiments/transfer_plot.py replay.png
```

## Disclaimers
- Exploratory sandbox, **not peer reviewed**; results are scratch runs on one laptop unless marked otherwise.
- New results here are regression pins and benchmarks against dense exact diagonalisation, **not** agreement with the paper. The nominal N=1 baseline differs from the 2015 numerical archive by 0.09466 RMS. A [retrospective replay](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) matches the 201 points with a finite oscillator at cutoff 10 and inferred settings. The original invocation remains unidentified.
- Solver benchmarks use dense exact diagonalisation as their reference. The Fig. 2 archive replay compares against historical numerics. Neither establishes agreement with measured populations.
- The anchor data below come from Clos et al., Phys. Rev. Lett. 117, 170401 (2016), DOI 10.1103/PhysRevLett.117.170401, and the group's 2014-2016 work. Cite the paper, not this repository, for them.
- Not included: the original measured Fig. 3 data files, the group's raw measurement archive, and any unpublished material.

## Anchor data (numerics/params/ref/)
| File | Year | Figure | Kind | Source |
|---|---|---|---|---|
| 1ion_wz0_exp.dat | 2014-15 | Fig. 2, N=1, wz=0 | measured (time [inferred: Rabi periods], sigma_z, error) | experiment of the PRL (group data) |
| 1ion_wz0_num_nc20.dat | 2015 | Fig. 2, N=1, wz=0 | numerical (time, sigma_z), filename says nc=20, see replay above | group numerics of 2015 |
| old_1ion_nums.txt | 2015-16 | Earlier sweep including the transient, N=1 | numerical (wz, mean, fluctuation) | group numerics of 2015/16 |
| old_2ion_nums.txt | 2015-16 | same, N=2 | numerical | group numerics of 2015/16 |
| old_3ion_nums.txt | 2015-16 | same, N=3 | numerical | group numerics of 2015/16 |
Columns of the old_* files are omega_z (MHz), mean mu, fluctuation delta, as read by numerics/stats_clos.py. The numbers are used as reference values only.

## Licences
- Code: MIT, see [LICENSE](LICENSE).
- Text, figures and the anchor data files: CC BY 4.0, see [LICENSE-text](LICENSE-text). The underlying publication retains its own terms. See [the reference-line provenance](explorer/FIGURE.md) for the scope of the digitized comparison.
