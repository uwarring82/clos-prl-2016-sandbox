# Clos PRL 2016 research handoff · 18 December 2026

**Residual analysis complete.** The [signed note](notes/2026-12-18-residual.md)
accounts for both variances at all seven 60-period peaks and the
strongest false alarm. The leading omitted 29.29 kHz product supports
five peak crossings. Extending the proxy to six detuned beats still
cannot yield a reversal with fixed resonant SD. Human review and
integration are pending.

## Verify the remote state before branching

The research stack was open on main at `d9a2e69`. The five earlier
[PR checks](notes/2026-12-18-review.md#reviewed-revisions) passed.
[PR #8 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50325889835)
passed at `3239af7`. [PR #9 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50330469456)
passed at `372bdf5`. [PR #10 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50332960816)
passed at `da33264`. [PR #11 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50338112061)
passed at `3310bc3`. [PR #12 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50344636032)
passed at `ca9fbcb`. The [start-phase protocol CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50345945760)
passed at `2d7a7ec`. [PR #13 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50347958228)
passed at `1e99e54`. The [reversal analysis CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50377712783)
passed at `e45efe6`. [PR #14 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50378315793)
passed at `dae466a`. The [residual analysis CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50382389488)
passed at `86e0a32`. Fetch current refs and check for intervening work.
Preserve signed files at their checkpoints. The linked PRs depend on
the preceding rows.

| Contribution | Branch | Checkpoint |
|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) · 201 numerical samples | repro/fig2-archive | `d7b674b` |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) · artwork and Fig. 3 | review/figure-comparison | `394eebf` |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) · displacement and sweeps | repro/effective-dimension | `a769bf2` |
| [#6](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/6) · population and rounding | repro/fig4-population | `54de4f7` |
| [#7](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/7) · scaling and paired July sweeps | analysis/fig4-scaling | `462cb53` |
| [#8](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/8) · independent review | review/fig4-independent | `3239af7` |
| [#9](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/9) · observation windows | study/one-ion-windows | `372bdf5` |
| [#10](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/10) · paired windows | study/paired-windows | `da33264` |
| [#11](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/11) · spectral decomposition | study/spectral-windows | `3310bc3` |
| [#12](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/12) · three-beat predictions | study/three-beat-prediction | `ca9fbcb` |
| [#13](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/13) · start phases | study/start-phase | `1e99e54` |
| [#14](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/14) · reversal audit | study/three-beat-reversals | `dae466a` |
| [Residual analysis](notes/2026-12-18-residual.md) | study/reversal-residuals | `86e0a32` analysis, followed by the signed note |

The [residual record](notes/timestamps/2026-12-18-residual.tsr) is
the twentieth DFN response. The suite passed 87 tests and three
subtests. Python, NumPy, SciPy, Matplotlib, pytest and OpenSSL 3
suffice for the offline checks.

```sh
git fetch origin
git status --short --branch
git log -8 --oneline --decorate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3 2026-12-18-deff 2026-12-18-population 2026-12-18-scaling 2026-12-18-review
python -I tools/verify_notes.py 2026-12-18-windows-plan 2026-12-18-windows
python -I tools/verify_notes.py 2026-12-18-paired-plan 2026-12-18-paired
python -I tools/verify_notes.py 2026-12-18-spectral-plan 2026-12-18-spectral
python -I tools/verify_notes.py 2026-12-18-forecast-plan 2026-12-18-forecast-lock 2026-12-18-forecast
python -I tools/verify_notes.py 2026-12-18-phase-plan 2026-12-18-phase
python -I tools/verify_notes.py 2026-12-18-reversal 2026-12-18-residual
python -I experiments/residual.py > replay.json
python -I experiments/residual_check.py > crosscheck.json
python -I experiments/residual_grid.py > grid.json
python -I experiments/residual_plot.py replay.png
(cd numerics && python -m pytest -q)
```

The window study is self-contained. For the [earlier Fig. 4 replay](notes/2026-12-18-review.md#reproduction-and-limits)
use the pinned arXiv v2 PDF, PyMuPDF 1.26.6 and public dynamics revision
`b7f1d7b`. The public scanner ran with supplemental local patterns.
The original private configuration was unavailable.

## Conclusions to carry forward

- [Residual analysis](results/residual/comparison.png). The
  [two variance budgets](results/residual/run.json) close within
  1.01 × 10⁻¹² of the 48 direct variances. Resonant beats support
  all seven peak reversals and oppose the false alarm. On the primary
  [grid](results/residual/grid.json), subtracting the detuned
  (1,2) × (7,8) term leaves 49 of 190 positive starts. Dropping all
  three differences linking (7,8) to the frozen gaps leaves 15 old
  positives and creates 16 near 2476.23. These are retrospective
  algebraic subtractions. The grid counts have no continuous enclosure
  for the modified expressions. The [check](results/residual/check.json)
  evaluates the listed contributions independently.
- [Three-beat reversal audit](results/reversal/comparison.png).
  The 60-period [proxy](results/reversal/run.json) has an upper bound
  of about −0.003459. Restoring the detuned SD alone gives 41 hits
  in one interval, 149 misses and 50 false alarms, all near-ties.
  Restoring the resonant SD alone produces no hits. The
  [independent replay](results/reversal/check.json) matches all
  36 confusion matrices. These substitutions use the known full
  dynamics. Treat them as retrospective. The three settings are
  exactly those frozen in #12. There is no 40/128 forecast.
- [Start phases](results/phase/comparison.png). At 60 periods the
  integer fraction is 1/3,012 and the fine fraction 190/385,536.
  These rates use equally weighted start phases. At 72 periods
  both vanish. The [between-sample bounds](results/phase/run.json)
  resolve all 14 crossings at 60 and exclude any at 72. At zero
  threshold the rate difference changes sign. [Shift exploration](results/phase/shifts.json)
  shows that a start spacing of 1/16 period can miss the shortest
  interval. A spacing of 1/32 catches all seven at every offset
  here, conditional on a numerical guard. Do not generalize this
  resolution to other traces or durations.
- [Forecast](results/forecast/comparison.png). The [predictions](results/forecast/predictions.json)
  for 24, 36, 60 and 72 periods underestimated spread by 1.62% to
  3.58%. These lengths share 3,001 centers. The mean absolute relative
  error is 2.63% against 28.29% for the inverse-length baseline.
  [Actual reversal counts](results/forecast/scores.json) were 673, 477,
  one and zero. The [local scan](results/forecast/miss.json) around
  the 60-period miss at start 120 gave 41 positives in 129 samples.
  The neighborhood was chosen after scoring. It includes the miss.
  The samples overlap. Do not extrapolate its fraction.
- [Spectral comparison](results/spectral/run.json). At matched centers
  the spread of the variance difference drops by a factor of 6.33
  from 12 to 48 periods. A 28.84 kHz contribution loses a factor of 12.45 in
  amplitude. A 12.08 kHz beat becomes the largest. Reversal counts
  change from 980/3,025 to 3/3,025. Keep this grid distinct from all
  integer starts. Doubling the rate gives 981 and three. The
  [quadrature check](results/spectral/check.json) confirms all 30
  ranks. The five largest terms at 48 periods plus D give the wrong
  sign for the three rare cases. This last result is exploratory.
- [Paired windows](results/paired/comparison.png). With a ±0.001
  near-tie band, 87/256 disjoint 12-period windows reverse the
  long ordering of +0.70 MHz and zero. The same 87 starts reverse
  at all four refined settings. At 48 periods none of 64 disjoint
  windows reverses. Among 3,025 overlapping integer starts, 520,
  699 and 1,486 reverse. No 192- or 768-period reversal was seen on
  this grid. Counts are descriptive. Keep the [exploratory follow-up](results/paired/followup.json)
  separate from the [planned comparisons](results/paired/run.json).
- [One-ion windows](results/windows/comparison.png). At 0, +0.70
  and +1.40 MHz the 12-period SD differs from the 3,072-period SD
  by −4.38%, +7.28% and −17.28%, respectively. The ordering between
  0 and +0.70 MHz reverses for all longer tested windows. The ordering
  was exploratory. The first 12-period block at +1.40 MHz has only six
  of 256 block SDs below it. The long reference is finite. No projection
  noise, measurement runs or five-ion simulation entered this comparison.
- [Population](notes/2026-12-18-population.md). Of 65 signed secant
  hits, 32 have identical printed endpoints. On 41 unequal pairs the
  square-root secant matches 33, the nonnegative fit 36 and the ordinary
  secant zero. Neither tested rule accommodates one ion at 1.80 MHz
  or two ions at 0.70 MHz even with the stated rounding allowance.
- [Scaling](notes/2026-12-18-scaling.md). The 58 symbols represent
  45 settings. The strict central gap selects 56 symbols. The 51 low
  symbols give a pooled exponent of 0.533 and a common within-count
  exponent of 0.208. Giving each setting equal total weight reduces
  the latter to 0.171. Four ions supply 64% of the within-count
  variation in log effective dimension. See the [review plot](results/review/fig4.png).
- All seven original high centers come from five ions. After substituting
  the ordinary thermal coordinate five stay above 25, three with their
  entire horizontal bars above 25. The guide comparison cannot determine
  a threshold or its physical cause. The highest five-ion cutoff reached
  by the [dense replay](results/deff/replay.json) is 2. The extrapolation
  depends on the printed endpoints at 6 and 7.

## Suggested bounded follow-up

1. Review the [variance decomposition](experiments/residual.py),
   [independent products](experiments/residual_check.py) and
   [grid subtraction](experiments/residual_grid.py). The 29.29 kHz
   product was chosen after viewing the results. Different pairs can
   have exactly equal frequencies. Preserve the pair labels.
2. A useful next test would model both detunings. Consider selecting
   a fixed number of signal lines by amplitude at each detuning and
   retaining all their centered products, including sums and the
   constant diagonal. Check the maximum possible SD contrast before
   scoring. Compare against the three-beat proxy on the same starts.
3. For a predictive test, first freeze the selection rule, baseline,
   threshold, metrics and a new domain. One candidate is a disjoint
   later block of the same deterministic traces. It tests transfer
   in time and cannot supply independent experimental trials. Check
   that no prior analysis used its targets. Report interval hits,
   false alarms and start fractions separately. Preserve signed files
   and use a separate branch, tests, DFN evidence and an updated handoff.
   Keep the historical mask and five-ion interpretation open.

Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
open. Check the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
for updates before another search. The summary writer, original mask
and APS artwork remain unverified. Keep restricted material in place.
[Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
tracks the separate participation and speed-limit questions.
