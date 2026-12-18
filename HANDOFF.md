# Clos PRL 2016 research handoff · 18 December 2026

**One-ion window control complete.** Read the
[prospective protocol](notes/2026-12-18-windows-plan.md) and
[results note](notes/2026-12-18-windows.md). Independent implementations
agree for all 180 cases. Human review and integration are pending.
A useful next step is to compare matched short blocks across detunings.

## Verify the remote state before branching

The research stack was open on main at `d9a2e69`. The five earlier
[PR checks](notes/2026-12-18-review.md#reviewed-revisions) passed.
[PR #8 CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50325889835)
passed at `3239af7`. The [protocol CI](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50329076088)
passed at `76949b5`. Fetch current refs and check for intervening work. Preserve every signed
file at its checkpoint. The linked PRs depend on the preceding rows.

| Contribution | Branch | Checkpoint |
|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) · 201 numerical samples | repro/fig2-archive | `d7b674b` |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) · artwork and Fig. 3 | review/figure-comparison | `394eebf` |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) · displacement and sweeps | repro/effective-dimension | `a769bf2` |
| [#6](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/6) · population and rounding | repro/fig4-population | `54de4f7` |
| [#7](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/7) · scaling and paired July sweeps | analysis/fig4-scaling | `462cb53` |
| [#8](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/8) · independent review | review/fig4-independent | `3239af7` |
| [Observation windows](notes/2026-12-18-windows.md) | study/one-ion-windows | `76949b5` plan, `2905142` analysis, `f058931` evidence |

The [window evidence](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/f058931)
includes the ninth DFN response. The local suite passed 43 tests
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
python -I experiments/windows.py > replay.json
python -I experiments/windows_check.py
(cd numerics && python -m pytest -q)
```

The window study is self-contained. For the [earlier Fig. 4 replay](notes/2026-12-18-review.md#reproduction-and-limits)
use the pinned arXiv v2 PDF, PyMuPDF 1.26.6 and public dynamics revision
`b7f1d7b`. The public scanner ran with supplemental local patterns.
The original private configuration was unavailable.

## Conclusions to carry forward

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

1. Independently review the [new program](experiments/windows.py)
   against the [plan](notes/2026-12-18-windows-plan.md) and
   [check](experiments/windows_check.py) at the evidence revision above.
   Keep the signed evidence unchanged. The earlier analysis records
   marginal block statistics, without paired block identities.
2. Before calculating paired counts, record the proposed comparison in
   a separate protocol. A specific question is how often 12-period
   blocks at +0.70 MHz exceed their time-matched zero-detuning blocks
   despite the opposite long-window ordering. Use the same time origin,
   thermal state and cadence at both detunings. Prespecify handling of
   near-ties and the cutoff and cadence checks. Report repeatability
   across starts as a deterministic fraction. Adjacent blocks can be
   correlated. This follow-up uses an already explored model.
3. Keep the 82 versus 92 sample ambiguity explicit. Neither a noiseless
   one-ion test nor a long finite reference settles the five-ion
   mechanism. Use a separate branch, tests, [DFN records](PROVENANCE.md#dfn-timestamp)
   and a precise handoff for new results.

Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
open. Check the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
for updates before another search. The summary writer, original mask
and APS artwork remain unverified. Keep restricted material in place.
[Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
tracks the separate participation and speed-limit questions.
