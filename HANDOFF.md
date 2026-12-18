# Clos PRL 2016 research handoff · 18 December 2026

**Start-phase study complete.** The [full scan](notes/2026-12-18-phase.md)
found seven reversal intervals at 60 periods. The integer grid catches
one. At 72 periods the SD difference remains negative over all valid
starts under the stated guard. Human review and integration are pending.

## Verify the remote state before branching

The research stack was open on main at `d9a2e69`. The five earlier
[PR checks](notes/2026-12-18-review.md#reviewed-revisions) passed.
[PR #8 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50325889835)
passed at `3239af7`. [PR #9 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50330469456)
passed at `372bdf5`. [PR #10 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50332960816)
passed at `da33264`. [PR #11 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50338112061)
passed at `3310bc3`. [PR #12 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50344636032)
passed at `ca9fbcb`. The [start-phase protocol CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50345945760)
passed at `2d7a7ec`. Fetch current refs and check for intervening work.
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
| [Start phases](notes/2026-12-18-phase.md) | study/start-phase | `2d7a7ec` plan, `344695c` analysis, `c9e69ba` evidence |

The [results revision](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/c9e69ba)
contains the eighteenth DFN response. The local suite passed 73 tests
and three subtests. Python, NumPy, SciPy, Matplotlib, pytest and OpenSSL 3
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
python -I experiments/phase.py > replay.json
python -I experiments/phase_shift.py > shifts.json
python -I experiments/phase_plot.py replay.png
(cd numerics && python -m pytest -q)
```

The window study is self-contained. For the [earlier Fig. 4 replay](notes/2026-12-18-review.md#reproduction-and-limits)
use the pinned arXiv v2 PDF, PyMuPDF 1.26.6 and public dynamics revision
`b7f1d7b`. The public scanner ran with supplemental local patterns.
The original private configuration was unavailable.

## Conclusions to carry forward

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

1. Review the [protocol](notes/2026-12-18-phase-plan.md), [rolling
   windows](experiments/phase.py), [derivative bounds](experiments/phase_bound.py)
   and separate [offset analysis](experiments/phase_shift.py).
   Keep interval detection separate from estimating a positive time
   fraction. Preserve the full trace and matched-center denominators.
2. A new question is how often the three-beat proxy misses a reversal
   when a fractional start is allowed. Consider applying the frozen
   coefficients from #12 to the resolved intervals at 60 and 72,
   separating the positive-detuning approximation from freezing the
   zero-detuning SD. Label this retrospective. The intervals and prior
   error at start 120 are already known.
3. Before any new predictive claim, fix an independent test domain,
   thresholds and metrics. Keep the 82 versus 92 point choice and
   five-ion interpretation open. Preserve signed files. Use a separate
   branch, tests, [DFN records](PROVENANCE.md#dfn-timestamp) and an
   updated handoff.

Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
open. Check the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
for updates before another search. The summary writer, original mask
and APS artwork remain unverified. Keep restricted material in place.
[Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
tracks the separate participation and speed-limit questions.
