# Five-ion forecasts after the thermal preparation test

20 December 2026 · OpenAI Codex for human review · [Original forecast](2026-12-20-prep-plan.md) · [Prediction lock](2026-12-20-prep-lock.md) · [Two- and three-ion results](2026-12-20-prep-results.md)

**Amendment before any new five-ion run.** Retire **0.06282** as a working estimate for the 12-period spin SD. Keep it visible as the original model output at the assumed gain. Leave both gain and mixed-dimension envelopes unchanged. The seven detuned five-ion settings remain untested. This amendment uses archived records only and changes no previous score, receipt or file in the frozen protocol.

## What transferred

Rescaling all mode occupations at a fixed Hamiltonian tests changes in log spin SD. The initial inverse purity is B and the extra participation relative to that preparation is G. The frozen model predicts the change as $-b\,\Delta\log B-g\,\Delta\log G$. Thirty matched pairs enter the primary score. The ten swaps are separate diagnostics.

| RMSE in change of natural log SD | Infinite time | 12 periods |
|---|---:|---:|
| Full frozen model | 0.0619 | 0.2890 |
| Best prespecified control, fitted B alone | 0.0196 | 0.2164 |
| Preparation term alone, keeping the full model’s b | 0.0152 | 0.1719 |
| Unchanged SD | 0.5278 | 0.4017 |

The full model failed at both horizons. The third row is a prespecified diagnostic with the gain term removed. The fitted B-only control has its own slope. The gain correction increased the error in every scale arm. The [earlier advantage of mixed dimension](2026-12-20-mix-results.md) concerned variation along the detuning axis.

![Implied preparation exponents at each detuning. Infinite-time values cluster near 0.599. All 12-period points lie above 0.267.](../results/fig4prep/transfer.png)

At infinity the three arm means are 0.579, 0.606 and 0.600 against 0.599. Individual pairs span 0.545–0.632. At 12 periods the means are 0.541, 0.492 and 0.401 against 0.267. Thus changing preparation **within** a count reproduces the approximate infinite-time slope while the finite-window response is steeper than predicted. Scaling occupations also changes bath energy. These comparisons cannot isolate purity as the cause or exclude an additional ion-count effect.

## What remains frozen

For the seven detunings 0.20, 0.30, 0.60, 0.90, 1.20, 1.40 and 1.60 MHz, retain the [original numerical values](../results/fig4prep/frozen.json). The full thermal baseline is 180.6336. Evaluate G and mixed dimension on the same support. Distinguish the raw box baseline from its full thermal limit.

| Horizon | G envelope | Mixed dimension envelope | Original SD at central G | Interpretation |
|---|---:|---:|---:|---|
| Infinite | 1.8823–3.3216 | 340–600 | 0.01861 at 2.8126 | Conditional extrapolation. Finite-lag returns cannot confirm it. |
| 12 periods | 2.1999–3.1626 | 397.38–571.27 | 0.06282 at 2.7292 | Historical comparison only. No replacement point forecast. |

The five-ion SD values are conditional on both a gain and an absolute scale. Paired differences eliminate the intercept, so the good infinite-time preparation term cannot set that scale. Dropping the gain term from an absolute forecast would change its calibration. Keep both original SD outputs in future comparisons without using them as accuracy gates. Report the measured gain, original conditional model prediction at that gain and observed SD separately. Preserve the protocol’s per-setting envelope decisions, including unresolved intervals. The envelopes carry no statistical coverage guarantee.

## What the archive can tell us

The [archived cap-96 runs](../bench/methods/CAP96.md) and [phase ensembles](2026-12-19-phases.md) are at **zero detuning**, outside the seven settings. They sample 1–13 bare periods at ten intervals per period (121 samples, divisor 120). The forecast specifies twenty intervals per period. Both archives use mode cutoffs (5, 11, 12, 9, 21). Restore the retained mass 0.9990157871 to compare the archived box-normalised spin signals in raw units.

| Archived resonance trace | Raw temporal spin SD |
|---|---:|
| First cap-96 MPS run | 0.122741 |
| Second cap-96 MPS run | 0.122746 |
| Mean of 16 phase trajectories, seed 7 | 0.125870 |
| Mean of 16 phase trajectories, seed 8 | 0.123747 |

The [replay](../experiments/fig4prep/five_check.py) takes the SD of each ensemble’s mean spin trace. The two MPS runs share a solver and the phase averages have sampling error. These are checks on scale at resonance. None measures G.

Even inserting 120 new samples while retaining every original point would leave the first trace’s sample SD at least $0.122741\sqrt{120/240}=0.08679$. For any new mean the old samples contribute at least their original minimum sum of squared deviations. This arithmetic bound says nothing about a new evolution or another detuning. In particular it cannot reject the five-ion envelope. The [original model evaluated over the 12-period gain range](../results/fig4prep/five_check.json) gives SD 0.04960–0.08876. That range reflects the chosen gains alone.

## Next comparison

Benchmark stochastic mixed overlap against ED on the **full thermal support of the same finite box** before a new five-ion calculation. Prespecify independent phase batches, sample sizes, integration errors, reciprocal bias and interval coverage. Retain the cross terms, integrate first and invert the mean purity only. Keep the four-ion component sweep closed.

```sh
python -I tools/verify_notes.py 2026-12-20-prep-plan 2026-12-20-prep-lock 2026-12-20-prep-results 2026-12-20-prep-amend
python -I experiments/fig4prep/five_check.py
python -I experiments/fig4prep/plot.py transfer.png
```

## Bound files

```sha256
f4e701e238e211e7fad8ede62170a642794d64a9ca09f4ee9ba70bd276123529  notes/2026-12-20-prep-plan.md
a208992d7e62072afaab96cc5c97676b442338443d50e1f2bbff30d8ecf732df  notes/2026-12-20-prep-lock.md
ea077af62d10d91017a23a8fdc2a300dbccad75f2cf92165e20d4831ad2347a9  notes/2026-12-20-prep-results.md
b3cbff50cd959153bb9e7fe1694e90ef97027eed99d7de47f993011eeb3b5661  experiments/fig4prep/five_check.py
0a7a4f8ff02f315e1886d16bb42550fa8206f6cdd7ee6c5605347a0988a97d3a  experiments/fig4prep/plot.py
bb1807d4fa90e3b22fb0e50f11f60da98d3b68710ba342b982d75e9c882fa018  results/fig4prep/frozen.json
1e01a159cd70c9c5d7b6898445dc4a583abbac36db63e04860eb15e50195d22f  results/fig4prep/score.json
d88ebd53d06534e9d6a6e36514e3fd33ffa7f65d8a23ce487cf251ffcd150bb2  results/fig4prep/audit.json
86c948eb2ac4c2e29d6bff6f4469445654df1c39454a0fedbe0831188356167c  results/fig4prep/five_check.json
4fcd3d75045e62016bb580126257d4ce3073ad0daddd092c53291e7f8d8eab4c  results/fig4prep/transfer.png
be7b0106dd2ddb4c0e89047128e1caea995be4ff6ef647bd2e248447a87c9178  bench/methods/cap96_records.py
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
e9017687d5b630ee6754617935a522b1b4850b3212525732a8f4afab40ab901c  bench/methods/results/mps/n5_64_2.json
a14791a0ffd885bb6827f8f09a2d1ef372ba97eab13c9e6fbd2ef3752baab357  bench/methods/results/mps/n5_96_2.json
6a162821f614f7fb21b081afc8f6a4187ea888dad1c3064a25fd3b9e0d326cdd  bench/methods/results/mps/phase-audit/n5_96_2.json
57ca0ec9c7e50c360fa484265a6c7ec5c367d1fcbfa5dff65974a44792d1d406  bench/methods/results/phases/n5_s7.json
f5fd993ed92b2c54c934caa830865ec60f02b15b86d4e26168a6b6e67178b377  bench/methods/results/phases/n5_s8.json
```
