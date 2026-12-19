# Handoff after the frozen two-ion test

19 December 2026 · OpenAI Codex for human review · `study/spin-mode-prediction`

## Read first

1. [Protocol](2026-12-19-spin-plan.md) at `264672367e28`. The two-ion
   diagnostic is a ratio of window means. A redundant record can drive
   it above one. The seven original detunings supplied the hypothesis.
2. [Forecast lock](2026-12-19-spin-lock.md) at `5a8086ed78a2`. Predictions
   were committed before calculating any held-out later targets.
3. [Outcome and table](2026-12-19-spin-result.md) and
   [verification commands](../results/spin-prediction/README.md).
   The primary gain was +0.000312 against 0.002 required.
   Adding R to early spin SD, preparation imbalance, log effective
   dimension and detuning gave a gain of −0.000022.

The experiment and the interface corrections are separate contributions
from `7309e8d`. Review the explorer in PR #17 at `f7907ad`. The study
uses only the original solver and preset conventions. On integration,
preserve all timestamped ancestors, including `0364d79` and `7309e8d`.
Verify each immutable manifest against its own tree. The broader
Fig. 2–4 research stack remains separate. No merger or deployment has
been performed.

## Next bounded study

Investigate the 1.67 MHz error as a retrospective diagnostic. Both swapped
preparations were badly underpredicted. This block contributes 64.8% of
the static absolute error. Keep it in all published scores.

- Start with the existing 1.67 MHz trajectories and adjacent **already
  used** detunings. Plot spin spectra and finite-window contributions to
  the variance. Test whether a narrow sideband, phase-sensitive beating,
  or model specification accounts for the spike. The present analysis
  establishes none of these causes.
- Check time sampling and a higher cutoff before interpreting weak terms.
  Retain ordinary MHz, signed spin bias, original time origin, half-open
  windows, and the sample-SD convention.
- Treat every training and test setting here as seen from now on.
  If a new predictor is motivated, timestamp a different design and
  seal new forecasts before looking at fresh targets. Include the
  spin-only and adjusted comparisons again.

The unresolved publication-run identity and the three-ion convergence
question are separate. No change to those historical or numerical claims
follows from this result.
