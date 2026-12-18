# Three-beat predictions before scoring

18 December 2026 · [Protocol](2026-12-18-forecast-plan.md) at `0687759` ·
[Forecast program](../experiments/forecast.py) ·
[Exact numerical predictions](../results/forecast/predictions.json)

The [prior spectral run](../results/spectral/run.json) fixes the three
beats, their complex amplitudes at 12 periods, the 48-period check
and the 3,072-period SDs. At this checkpoint we have computed the
predictions only. No target at the four test durations entered them.
The forecast program recorded a start at 16:53:56 UTC.

## Predictions at cutoff 30 and 64 samples per bare Rabi period

The spread is the population SD across 3,001 matched positions of
the difference in temporal spin variances, +0.70 MHz minus zero.
The baseline is the prior 48-period spread times 48/L.

| Length L | Predicted spread | Baseline | Negative | Near-tied | Reversed |
|---:|---:|---:|---:|---:|---:|
| 24 | 0.01276246 | 0.00894429 | 2,272 | 74 | 655 |
| 36 | 0.01078057 | 0.00596286 | 2,423 | 80 | 498 |
| 60 | 0.00456155 | 0.00357772 | 3,001 | 0 | 0 |
| 72 | 0.00327104 | 0.00298143 | 3,001 | 0 | 0 |

All three predicted changes in spread between adjacent **test**
lengths are downward. This makes no prediction of monotonicity
at intermediate lengths. The primary goal is a spread error within
10% at every test length. We assess classifications separately with
the specified SD proxy and ±0.001 band.

Doubling the cadence gives 656 predicted reversals and 73 near-ties
at 24 periods. The other class totals agree. Raising the cutoff to
40 leaves all predicted totals unchanged. The JSON stores grid
endpoints, signed frequencies, complex coefficients relative to each
window start, class totals and baseline predictions for all twelve
cases. The largest error in reconstructing a prior 48-period complex
coefficient is below $1.4\times10^{-18}$.

Run `python -I experiments/forecast.py` from the repository root.
Compare the numerical fields allowing for floating-point roundoff.
A later scoring program must read the stamped predictions. Preserve
this record even if the accuracy goal fails.

OpenAI Codex prepared this forecast for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text and derived records are CC BY 4.0.

```sha256
8dc936b1117ddf3adde597ccef6f870248043e095f85904b021af03355c0b290  experiments/protocols/prediction.json
f38a645b209d58e6d8f2816c055403244d7cb9ab9002ff3f0ec22a2ea1352e88  notes/2026-12-18-forecast-plan.md
59fd8fd7d79436a0119593f0ebf397dc73e362170d68fad14d79f54aa6fc5280  notes/timestamps/2026-12-18-forecast-plan.tsq
038adedf907b4e20abce6c6fda39123422b99d3e9c992c79146bf6d8aa82aea4  notes/timestamps/2026-12-18-forecast-plan.tsr
b3faf116c26df94a38d2190776182b53d56a95878adb42eddb9abd391884a41f  results/spectral/run.json
f02fb7b7c0e10b75e586f7af18654dbae6a179ffd98674dc82ac48e1f3ebadd1  experiments/spectral.py
a8acee589499fd67896a98f9864c386edd04365f52f735c2216a8c788e68250f  experiments/forecast.py
2bba9bd0f52c04cc22473576481f66fad09e7464b97776ea78187406025a6799  results/forecast/predictions.json
```
