# Clos PRL 2016 research handoff · 18 December 2026

**Paired comparison complete.** The [protocol](notes/2026-12-18-paired-plan.md)
was frozen before counting. The [results note](notes/2026-12-18-paired.md)
reports 87 reversals, one near-tie and 168 same-order pairs among 256
matched 12-period windows. Human review and integration are pending.
The next physics question is which spectral contributions account
for the strong dependence on observation time.

## Verify the remote state before branching

The research stack was open on main at `d9a2e69`. The five earlier
[PR checks](notes/2026-12-18-review.md#reviewed-revisions) passed.
[PR #8 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50325889835)
passed at `3239af7`. [PR #9 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50330469456)
passed at `372bdf5`. The [paired protocol CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50331364557)
passed at `59fb6fe`. Fetch current refs and check for intervening work.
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
| [Paired windows](notes/2026-12-18-paired.md) | study/paired-windows | `59fb6fe` plan, `7a39ef9` analysis, `cb092e9` evidence |

The [paired evidence](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/cb092e9)
includes the eleventh DFN response. The local suite passed 49 tests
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
python -I experiments/paired.py > replay.json
python -I experiments/paired_followup.py > followup.json
(cd numerics && python -m pytest -q)
```

The window study is self-contained. For the [earlier Fig. 4 replay](notes/2026-12-18-review.md#reproduction-and-limits)
use the pinned arXiv v2 PDF, PyMuPDF 1.26.6 and public dynamics revision
`b7f1d7b`. The public scanner ran with supplemental local patterns.
The original private configuration was unavailable.

## Conclusions to carry forward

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

1. Review the [paired implementation](experiments/paired.py) and
   [verification](numerics/test_paired.py) at the evidence revision.
   The observed ordering and counts are already known. Avoid claiming
   a universal time scale or an infinite-time reference.
2. Consider a separate, prospective spectral analysis of the same
   two one-ion signals. Before ranking contributions, fix the
   frequency convention, handling of equal and nearly equal gaps,
   numerical tolerances, attribution rule and validation windows.
   Reconstruct the SD using the finite sampled sums for both moments,
   subtracting the square of each window mean. Keep the thermal
   mixture and the sample variance divisor fixed. Test agreement
   against direct time-domain values before interpreting individual
   terms or interference between nearby frequencies.
3. Check how the spectral account changes from 12 to 48 periods.
   Separate any dependence on the start phase or sampling rate from
   a change in the observation length. Preserve the 82 versus 92
   historical sample ambiguity. A one-ion mechanism by itself cannot
   resolve the five-ion interpretation. Keep this work on a separate
   branch with tests, [DFN records](PROVENANCE.md#dfn-timestamp) and
   an updated handoff.

Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
open. Check the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
for updates before another search. The summary writer, original mask
and APS artwork remain unverified. Keep restricted material in place.
[Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
tracks the separate participation and speed-limit questions.
