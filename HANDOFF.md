# Clos PRL 2016 research handoff · 18 December 2026

**Next task.** Independently review the Fig. 4 population reconstruction
and the [scaling sensitivity](notes/2026-12-18-scaling.md). A fresh review
is especially useful for separating the pooled trend from dependence on
ion count. The paired July check is complete. The original summary writer
is still missing.

## Check the remote state first

The following revisions were open for review when this work began.
The research branches form a stack on main at `d9a2e69`. All four
earlier PR checks passed. Fetch current refs before branching. Review
in dependency order and preserve the signed files at their checkpoints.

| Contribution | Branch | Checkpoint |
|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) · 201 numerical samples | repro/fig2-archive | `d7b674b` |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) · artwork and Fig. 3 | review/figure-comparison | `394eebf` |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) · displacement and sweeps | repro/effective-dimension | `a769bf2` |
| [#6](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/6) · population and rounding | repro/fig4-population | `54de4f7` |
| [Scaling sensitivity](notes/2026-12-18-scaling.md) · this contribution | analysis/fig4-scaling | `f3dcdd8` analysis, `2d94b5e` evidence |

The [evidence commit](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/2d94b5e)
has the new DFN response and all six lab notes. The local suite passed
33 tests and three subtests. Python, NumPy, SciPy, Matplotlib, pytest and
OpenSSL 3 suffice for the following checks.

```sh
git fetch origin
git status --short --branch
git log -6 --oneline --decorate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3 2026-12-18-deff 2026-12-18-population 2026-12-18-scaling
python -I experiments/fig4_scaling.py
(cd numerics && python -m pytest -q)
```

For the full external replay, use the [commands and pinned inputs](notes/2026-12-18-scaling.md#5-reproduction-and-limits)
with PyMuPDF 1.26.6. Nothing from the restricted archive was used.
The public scanner ran with supplemental local patterns. The original
private configuration was unavailable.

## What the evidence supports

- The [one-ion replay](notes/2026-12-18-deff.md) traces 2.857 at zero
  detuning to a fourth-order displacement. It keeps ordinary thermal
  weights in Eq. (5). Of 1,415 July 17 raw rows, 1,096 were replayed
  and 319 remain open, including moving-block calculations.
- The **postprocessing coordinate** follows normalized square roots of
  thermal weights. For five ions it gives 0.642883 at cutoff 7, compared
  with ordinary probability 0.934525. The final coordinate has one
  distinct value per ion count. The other cutoffs in the microcanonical
  table and 79 Fig. 6 positions corroborate the pattern.
- The signed secant gives 65/82 direct matches. A nonnegative-slope fit
  gives 68/82. Rounding makes 77 and 80 rows respectively compatible.
  The original writer, input precision and optimizer remain unknown.
  Neither prescription validates the extrapolation to infinite cutoff.
- The [five-ion Fig. 1(c) check](results/population/fig1.json) distinguishes
  the archive summary from the 15 vector positions. Equal occupations
  recover the plotted centers. Using the Fig. 4 occupations recovers the
  archived summary. All graphical checks are for arXiv v2. Direct APS
  comparisons remain open.
- [July 4 and 17](results/scaling/july.json) share 52 final pairs, including
  both rounding counterexamples. Each pair shares at least four terminal
  values. All 30 pairs that changed have different offsets.
- The [58-symbol comparison](results/scaling/fig4.json) tests the fixed
  guide 0.370/√D. The pooled exponent for 51 symbols changes from 0.533
  to 0.548 on moving only the five-ion series to the ordinary thermal
  coordinate. Within each ion count the common exponent stays near 0.21.
  All seven original centers above 25 belong to the five-ion group.
  The two that move below 25 already had bars spanning it.

## Suggested independent review

1. Recheck the arXiv v2 axes and guide normalization using only the two
   outer ticks and opposite error-bar endpoints. Match symbols against
   the July table and compare the resulting grid to the stored records.
   Separate 58 symbols from 45 unique settings and the 56-symbol strict
   selection. Check the original [archive findings](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
   and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7)
   for updates before starting another source search.
2. Independently estimate the descriptive slope using one intercept per
   ion count. Check how much variation in log D is between groups. Keep
   the 51 original symbols fixed before reapplying the split at 25.
   Check the five remaining high points against the guide and the bars.
   Review the limits on interpreting a threshold or a finite-time effect.
3. Record the reviewed commits, CI and any discrepancies in the review.
   [Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
   remains open for provenance. A useful next physics study would compare
   matched finite and long observation windows in a tractable simulation,
   with the estimator and noise assumptions fixed in advance. The
   original measurements and analysis writer would help assess how much
   of this can be tested directly. Keep restricted material in place.
   [Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
   tracks the separate participation and speed-limit work.
