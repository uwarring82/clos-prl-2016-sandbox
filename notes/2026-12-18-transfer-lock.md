# Freeze the numerical predictions before the full simulation

18 December 2026 · [Protocol](2026-12-18-transfer-plan.md) at `a13d9e7` ·
[Selector output](../results/transfer/selection.json) ·
[Prediction record](../results/transfer/predictions.json)

DFN timestamped the selection and test protocol at 20:41:07 UTC.
The reduced prediction run recorded a start at 20:42:13 UTC. This
checkpoint contains only predictions for the later block, no full
simulation targets. The selected model remains **32 lines per detuning**.

## Frozen predictions at cutoff 30 and 64 samples per period

The time block is [3073,6145) in bare Rabi periods. Rates use 385,536
starts at 60 periods and 384,000 at 72. The final complete start at
each length is checked separately. A reversal requires the temporal
sample SD at +0.70 MHz to exceed that on resonance by more than 0.001.

| Model | Positive starts at 60 | Runs at 60 | Largest d at 60 | Positive starts at 72 | Largest d at 72 |
|---|---:|---:|---:|---:|---:|
| Original three beats | 0 | 0 | −0.003984 | 0 | −0.004832 |
| 8 lines per detuning | 94 | 5 | +0.002008 | 0 | −0.002443 |
| 16 lines per detuning | 165 | 5 | +0.002024 | 0 | −0.001649 |
| **32 lines per detuning** | **165** | **5** | **+0.002213** | **0** | **−0.002207** |
| 64 lines per detuning | 182 | 5 | +0.002331 | 0 | −0.002102 |

Equal counts need not select the same starts. The primary model
predicts these five runs on the 1/128-period grid. Both ends are
included. No interpolation is applied.

| First start | Last start | Positive starts | Peak start |
|---:|---:|---:|---:|
| 3260.1875 | 3260.6328125 | 58 | 3260.5234375 |
| 4703.640625 | 4703.7265625 | 12 | 4703.6796875 |
| 4778.9453125 | 4779.21875 | 36 | 4779.0546875 |
| 4780.375 | 4780.5859375 | 28 | 4780.4921875 |
| 4780.875 | 4781.109375 | 31 | 4781.0 |

The [program](../experiments/transfer.py) sums the retained lines
on the absolute clock and applies sliding sample variances at the
chosen cadence. The [independent calculation](../experiments/transfer_check.py)
uses Laguerre matrix elements, cosine sums and FFT convolution, plus
centered pair sums at selected positions. All reduced labels agree.
The largest checked absolute discrepancy is below $2.30\times10^{-11}$.

Reproduce with `python -I experiments/transfer.py`. The settings,
line lists and original three-beat coefficients determine every
numerical forecast. In the record, k=0 denotes that baseline. Class
counts are ordered negative, near-tie, positive. Each SHA-256 label
digest covers the ordered classes as bytes 0, 1, 2 including the
separate endpoint. Check those digests before comparison with the
full model. Retain every model and both durations under the original
scoring rules regardless of outcome.

OpenAI Codex prepared this record for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text, figures and derived records are CC BY 4.0.

```sha256
1ca74c19ddb6390ef5d2908d2d5260b6571b573f38375dc6d8f828190c85d324  notes/2026-12-18-transfer-plan.md
80c7bc6532fe0b40c450796fbde6c86771306146e5db341945ca574d34979060  notes/timestamps/2026-12-18-transfer-plan.tsq
a4ce768fae60d3c79619cc53f5796f4a901ff8db1fbb0d673667bb162948b889  notes/timestamps/2026-12-18-transfer-plan.tsr
d7f7283e53fbadcd4a5aeb2c8722c37a81f5dbdd2ed5edb8866b927c47095f7d  experiments/protocols/transfer.json
0308274f2ddd08d7852baee168b62d5254f9ddd35b81291e8aff6c91946c5cb9  experiments/transfer_select.py
d12045bc8969c140a86173b9888aea7bbda533c23f263f23c12403e197ee2685  experiments/transfer.py
e4ee86406c147d9bd5533cc6566d86aef50658b77d12f9cd0f17841f799ee580  experiments/transfer_check.py
657ef12e48301ce3c6c20f257623f99ef8cba3e72a5793419aa45afa54e0ff5c  numerics/test_transfer.py
7ba62b7b16785d0755d043166ed0521bbcfa553cf29c52bc57601816427aca83  numerics/test_transfer_check.py
2bba9bd0f52c04cc22473576481f66fad09e7464b97776ea78187406025a6799  results/forecast/predictions.json
fb3f1fd94b10cdbd26d592e89e77bbc6755f8e4bf81b0556c8b85b7ce3641749  results/transfer/selection.json
0d5772b2668893300a70f2d390a1a2aa58f70d676dfc7c8047e10046c11d7bdf  results/transfer/predictions.json
```
