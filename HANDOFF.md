# Clos PRL 2016 research handoff · 18 December 2026

**Next numerical task.** Test the last-step fit across the July 4 and
July 17 Fig. 4 sweeps. Start from the [population note](notes/2026-12-18-population.md)
and [82-row comparison](results/population/fig4.json). Prioritize one ion
at 1.80 MHz and two ions at 0.70 MHz. Even after rounding, neither fits
the nonnegative-slope reconstruction.

## Check the remote state first

The following revisions were open for review when this work began.
The research branches form a stack on main at `d9a2e69`. All three
earlier PR checks passed. Fetch current refs before branching. Review
in dependency order and preserve the signed files at their checkpoints.

| Contribution | Branch | Checkpoint |
|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) · 201 numerical samples | repro/fig2-archive | `d7b674b` |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) · artwork and Fig. 3 | review/figure-comparison | `394eebf` |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) · displacement and sweeps | repro/effective-dimension | `a769bf2` |
| [Population analysis](notes/2026-12-18-population.md) · this contribution | repro/fig4-population | `202e83c` analysis, `c2a4828` evidence |

The [evidence commit](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/c2a4828)
has the new DFN response and all five lab notes. The local suite passed
28 tests and three subtests. Python, NumPy, SciPy, Matplotlib, pytest and
OpenSSL 3 suffice for the following checks.

```sh
git fetch origin
git status --short --branch
git log -6 --oneline --decorate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3 2026-12-18-deff 2026-12-18-population
(cd numerics && python -m pytest -q)
```

For the full external replay, use the [commands and pinned inputs](notes/2026-12-18-population.md#5-reproduction-and-limits)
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

## One bounded follow-up

1. Read the [archive checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3#issuecomment-7842291982)
   and [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7).
   The Ateam located summary inputs and a Mathematica assembly notebook.
   The summary writer is still missing. Leave restricted material in place.
2. At the pinned [legacy revision](https://github.com/uwarring82/iontrap-dynamics/tree/b7f1d7bea783d98119781ff2966b3939f9958346/legacy/clos%202016%20prl),
   compare the July 4 and July 17 tables by ion count and detuning.
   Hash the July 4 inputs and verify the row grids. Check which pairs
   have identical printed endpoints but changed earlier trajectories.
   Compare the summary offsets for these pairs, including ties and falls.
3. Before testing any new fit on July 4, record its parameter and stopping
   rules. Keep shared endpoints separate from independent challenges.
   Compare center and half-width jointly. Report the two counterexamples
   even if a different fit improves aggregate agreement. Do not infer the
   historical optimizer solely from a match.
4. Save the analysis, tests and a new dated [DFN-stamped note](PROVENANCE.md#dfn-timestamp).
   Keep [#3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
   open. Link the review branch and CI. The figure masks, two four-ion
   Fig. 3 points and scaling assessment remain separate questions.
   [Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
   tracks the later participation and speed-limit work.
