# Clos PRL 2016 • Research handoff • 18 December 2026

**Next task.** Reconstruct how the July 17 numerical sweeps became the
effective dimensions and horizontal uncertainties in Fig. 4. Start with
the five-ion population convention. The one-ion discrepancy at zero
detuning is resolved. The original postprocessing code is still missing.

## Start here

Read [sandbox issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3),
the [effective-dimension note](notes/2026-12-18-deff.md) and
[OneWorld issue #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7).
Check for new Ateam findings and PR reviews before starting. The Ateam
has the archive search. The numerical investigation can proceed independently.

At handoff, main was `d9a2e69`. All three PRs were open and unmerged.
Each row builds on the one above it. The commits below identify the
scientific checkpoints. This handoff follows the last one.

| PR | Branch | Scientific commit | Evidence |
|---|---|---|---|
| [#2](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) | `repro/fig2-archive` | `d7b674b` | [Fig. 2 replay](notes/2026-12-18-fig2-archive.md) |
| [#4](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/4) | `review/figure-comparison` | `394eebf` | [Comparison](notes/2026-12-18-comparison.md) and [Fig. 3](notes/2026-12-18-fig3.md) |
| [#5](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/5) | `repro/effective-dimension` | `63a27d9` | [Numerical sweep](results/deff/replay.json) and [figure checks](results/deff/figure.json) |

Fetch the current refs. If the stack is unchanged, branch from the tip of
PR #5. If it has moved, use the reviewed descendant containing all four
notes. Keep the existing PRs available for human review.

From a clean checkout with Python, NumPy, SciPy, Matplotlib, pytest and
OpenSSL 3, run the following baseline. [CI at the scientific checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50305136850)
passed 22 tests and 3 subtests.

```sh
git fetch origin
git status --short --branch
git log -5 --oneline --decorate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-comparison 2026-12-18-fig3 2026-12-18-deff
python -I experiments/deff_history.py
(cd numerics && python -m pytest -q)
```

The one-ion check should print 2.85725963 for the historical fourth-order
polynomial and 2.90068778 for the finite exponential at identical settings.
The historical calculation uses one polynomial per mode and thermal sums
through level 100. It matches all 1,096 tested July 17 entries to three
decimals. The other 319 rows include larger and moving-block calculations.

## One bounded contribution

1. **Start with a traceable row.** Follow the input links and pinned versions
   in [section 5 of the lab note](notes/2026-12-18-deff.md#5-reproduction-and-timestamp).
   In the July 17 five-ion table at zero detuning, cutoffs 6 and 7 give
   10.110 and 11.151. The summary center is 13.35832036 and column five
   is 2.20732036. The displayed half-width is half of column five.
2. **Test a prediction for the population.** At cutoff 7 the summary gives
   0.6428828884. Independent thermal modes give 0.9345252680. The empirical
   half-exponent product gives 0.6428182520. Inspect
   [the existing extrapolation check](experiments/deff_figure.py).
   It uses the observed final population to calculate the previous one.
   A stronger test predicts both from inputs alone. Check index conventions,
   thermal normalization, rounding and the treatment of nonmonotonic steps.
3. **Test all 82 settings.** Record residuals by ion count for the population,
   center and half-width. The conditional calculation matches all 29
   four- and five-ion centers, but only 36 of the remaining 53 within
   10⁻⁶. Carry the ±0.0005 rounding interval of each printed sweep value
   through the extrapolation. Report counterexamples and distinguish a
   compatible reconstruction from a recovered historical algorithm.
4. **Publish the evidence.** Add a separate script, regression tests,
   machine-readable results and a new dated lab note with input versions,
   commands, limitations and a SHA-256 manifest. Obtain a DFN RFC 3161
   timestamp and verify it offline following [PROVENANCE.md](PROVENANCE.md#dfn-timestamp).
   Preserve the signed files, original data and pinned solver. Push the
   branch, verify CI at its head and link the evidence in issue #3.
   Earlier scans used the public checks plus supplemental local patterns
   because the private rules were unavailable. State what was actually run.

## Open threads after this checkpoint

- The [source inventory](results/deff/sources.json) identifies precursor
  plotters and TeX job names. Check any recovered files against their
  contents and hashes. The graphical comparisons use arXiv v2. The final
  APS artwork remains unverified.
- Fig. 3 still has two unmatched four-ion pairs at 2.78 and 2.86 MHz.
  The strict 0.1 central-value rule accounts for 56 of 58 Fig. 4 symbols.
  Check the original mask before drawing conclusions about selection.
- Keep the published scaling results fixed during this investigation.
  [Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)
  tracks the later spectral participation and quantum speed-limit work.
