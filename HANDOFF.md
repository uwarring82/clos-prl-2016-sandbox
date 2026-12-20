# Research handoff · 20 December 2026

[Reading guide](notes/INDEX.md) · [Pre-release scope](RELEASE.md) · [18 December checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/blob/1110adac61c2/HANDOFF.md)

## Integrated evidence

The solver stack through `ebf3b27`, fresh-phase audit at `fdd68bb` and timing comparison at `65adb07` are included with their histories. Use the [cap-96 path amendment](bench/methods/CAP96.md) before replaying either run. The two sets of trace files differ, and both are retained. The [phase audit](notes/2026-12-19-phases.md) qualifies the initial five-ion typicality discrepancy. [Dense versus MPS timings](notes/2026-12-19-ed-mps.md) compare specific implementations at unequal accuracy.

## Next physics question

How much of the apparent Fig. 4(b) slope can a finite window produce? The [review](notes/2026-12-18-review.md) assigns roughly 64% of within-count log-dimension variation to four ions in the restricted artwork fit. Use distinct settings with separate ion intercepts and also report the pooled slope. Keep the 27 settings at one to three ions separate from a second tier adding nine four-ion settings. The tractable four-ion cutoff 6 belongs to the dynamics row of Table II. The Fig. 4 dimension row used 12.

Freeze a protocol before computing the setting grid. Compare finite and infinite spin fluctuations by dense ED. Measure sensitivity of the spin SD and effective dimensions separately. Include component and full-mixture return probabilities, matched and deliberately mismatched lengths and a constant baseline within ion count. The five-ion high-dimension region remains open. Thermal component sampling needs an accurate return integral before inversion.

## Independent method work

Revisit the [three-ion tree](notes/2026-12-19-spin-multi.md) only after fixing a transferable tree rule and varying padding or the linear algebra environment. A single regrouping improvement or repeat pair cannot separate sensitivity to implementation from convergence. Test discarded-weight control in the MPS. Keep the original pointwise failures in the record even when an observable is less sensitive.

The [figure provenance issues](https://github.com/uwarring82/clos-prl-2016-sandbox/issues) remain open. Obtain human scientific review, co-author notice and rights clarification for anchor data before a DOI deposit.
