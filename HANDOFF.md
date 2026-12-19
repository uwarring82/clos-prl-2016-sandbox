# Clos PRL 2016 research handoff · 18 December 2026

**Review complete.** The [independent computational review](notes/2026-12-18-review.md)
found no blocking numerical discrepancy in PRs #6 and #7. Human review
and integration are pending. The next physics question is how much a
finite observation window can change the measured fluctuation at fixed
Hamiltonian. Keep that study separate from the review.

## Verify the remote state before branching

The research stack was open on main at `d9a2e69`. All five earlier
[PR checks](notes/2026-12-18-review.md#reviewed-revisions) passed.
Fetch current refs and check for intervening work. Preserve every signed
file at its checkpoint. The linked PRs depend on the preceding rows.

| Contribution | Branch | Checkpoint |
|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) · 201 numerical samples | repro/fig2-archive | `d7b674b` |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) · artwork and Fig. 3 | review/figure-comparison | `394eebf` |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) · displacement and sweeps | repro/effective-dimension | `a769bf2` |
| [#6](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/6) · population and rounding | repro/fig4-population | `54de4f7` |
| [#7](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/7) · scaling and paired July sweeps | analysis/fig4-scaling | `462cb53` |
| [Independent review](notes/2026-12-18-review.md) | review/fig4-independent | `802976b` analysis, `c6cc0cd` evidence |

The [review evidence](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/c6cc0cd)
includes the seventh DFN response. The local suite passed 37 tests
and three subtests. Python, NumPy, SciPy, Matplotlib, pytest and OpenSSL 3
suffice for the offline checks.

```sh
git fetch origin
git status --short --branch
git log -8 --oneline --decorate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3 2026-12-18-deff 2026-12-18-population 2026-12-18-scaling 2026-12-18-review
(cd numerics && python -m pytest -q)
```

For the [full external replay](notes/2026-12-18-review.md#reproduction-and-limits)
use the pinned arXiv v2 PDF, PyMuPDF 1.26.6 and public dynamics revision
`b7f1d7b`. The public scanner ran with supplemental local patterns.
The original private configuration was unavailable.

## Conclusions to carry forward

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

1. Read the [time-grid comparison](notes/2026-12-18-comparison.md) and
   [solver history](notes/2026-12-18-deff.md). Choose a tractable one-
   or two-ion case with a reproducible Hamiltonian and thermal state.
   Record the cutoff, detunings, window start and lengths in Rabi periods,
   sampling interval, fluctuation estimator, noise model and convergence
   criteria **before** comparing windows. A noiseless baseline separates
   unitary dynamics from projection noise.
2. Use nested windows on the same simulated trace. Keep the estimator
   and cadence fixed. Check cutoff and sampling sensitivity. Distinguish
   a long finite reference from an infinite-time prediction. Keep the
   82 versus 92 sample ambiguity explicit. A small-system control alone
   cannot resolve the five-ion mechanism.
3. Save the protocol, program, tests and new results on a separate
   branch. Follow the [DFN procedure](PROVENANCE.md#dfn-timestamp) for
   new lab notes and leave the next precise checkpoint.

Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
open. Check the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
for updates before another search. The summary writer, original mask
and APS artwork remain unverified. Keep restricted material in place.
[Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
tracks the separate participation and speed-limit questions.
