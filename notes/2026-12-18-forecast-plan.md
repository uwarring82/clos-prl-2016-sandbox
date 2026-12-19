# Can three fixed beats predict other observation lengths?

18 December 2026 · [Settings](../experiments/protocols/prediction.json) ·
[Prior results](2026-12-18-spectral.md) at `3310bc3`

The 12- and 48-period decompositions and the long reference are known.
The [handoff](https://github.com/uwarring82/clos-prl-2016-sandbox/blob/3310bc3/HANDOFF.md)
proposed testing 24, 36, 60 and 72 bare Rabi periods. We will first
publish this protocol, then stamp and push **numerical predictions**
before evaluating the target windows. The test holds out durations
of the same deterministic signals. It uses no new measurements.
Keep every length, even when a predicted beat is strongly attenuated.

## Common grid and target

Use the [one-ion model](2026-12-18-windows-plan.md) unchanged, including
the projected exponential, thermal mean 0.8, spin up and no noise. Use
cutoff 30 and 64 samples per period, then separately double the rate
and raise the cutoff to 40. Use the original reference interval
[1, 3073) at each setting. For each integer anchor $x=1,\ldots,3001$,
start a length $L$ window at $u=x+(72-L)/2$ with $N=rL$ samples
$u+k/r$, $k=0,\ldots,N-1$. Thus all four durations share sample centers
within each rate. Keep these 3,001 positions even for the short windows.

Let $s_f$ be the temporal sample SD of the thermal expectation of spin z,
at detuning $f$ in MHz, using the window's own mean and divisor $N-1$.
Define $V=s_{+0.70}^2-s_0^2$. The **primary target** at each length
is the population SD of V over the 3,001 positions. Overlapping windows
are dependent. The score is descriptive.

## Prediction using only prior records

Keep exactly the three +0.70 MHz difference terms defined by the
energy-index pairs in the settings. Their approximate absolute beat
frequencies are 28.84, 12.08 and 16.76 kHz. Use their full signed
frequencies and complex coefficients in the [prior run](../results/spectral/run.json)
at each setting. No ranking, fitting or adjustment on the target lengths.

For signal frequencies $a,b$ in cycles per period and the sampled
geometric mean $K_L(f)=N^{-1}\sum_{k=0}^{N-1}\exp(2\pi i f k/r)$, use

$$
H_L(a,b)=\frac{4N}{N-1}\left[K_L(a-b)-K_L(a)K_L(-b)\right],
\qquad C_L=C_{12}H_L/H_{12}.
$$

Check the recovered complex coefficient at 48 against the prior
record to within $10^{-10}$. Each term contributes
$\operatorname{Re}(C_L\exp(2\pi i(a-b)u))$. Let P be their sum.
The predicted spread is the population SD of **the sum P** over the
common positions. This retains interference between terms. Record
all complex coefficients, spreads, baseline values and secondary
class counts before evaluating any target. The formulas and grid
specify the full point predictions.

## Fixed scores

1. **Spread.** Report signed relative error (prediction divided by
   target minus one). The primary claim requires absolute error at
   most 10% at **each** of the four lengths at cutoff 30 and rate 64.
   This is a chosen accuracy goal. Report the two numerical controls
   separately. Compare the unweighted mean absolute relative error
   across the four lengths with a single inverse-length baseline,
   $48\,\sigma_{48}/L$, using the published 48-period spread on
   its original 3,025 centers at the corresponding setting.
2. **Shape.** Report the directions of changes in spread between
   consecutive test lengths in ascending order, Pearson correlation
   of P with V and the population SD of $V-P$ divided by that of V.
   The last metric is centered residual RMS relative to target spread.
   No rescaling, intercept fitting or phase adjustment.
3. **Reversals.** Separately estimate the SD contrast with
   $\widehat d=\sqrt{s_{+,*}^2+P}-s_{0,*}$ using only the two
   previously reported 3,072-period SDs at this setting. Fail if
   the radicand is negative. A positive classification requires
   $d>0.001$ with the closed near-tie band $|d|\le0.001$. Score
   against $d=s_{+0.70}-s_0$ with a three-class confusion matrix
   (actual rows, predicted columns, negative, near-tie, positive).
   Give hits, false alarms, misses, precision and recall for the
   positive class. Leave ratios with zero denominator undefined.
   This proxy freezes the zero-detuning SD and approximates the
   positive-detuning variance offset. Its success is separate from
   the spread criterion.

## Independent checks

Use direct sample SDs from the real-basis trace for targets. Compare
both SDs and their difference at every position with a complex-basis
propagation and rolling moments. Require agreement within $10^{-8}$
and identical labels. Check long-reference SDs too. Recompute the
three term coefficients independently from the real Laguerre matrix
elements and direct sampled products to within $10^{-10}$. Report
any discrepancies before interpreting scores. Keep the 82 versus 92
historical mask unresolved and limit conclusions to this one-ion model.

OpenAI Codex prepared this plan for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text and derived records are CC BY 4.0.

```sha256
8dc936b1117ddf3adde597ccef6f870248043e095f85904b021af03355c0b290  experiments/protocols/prediction.json
b3faf116c26df94a38d2190776182b53d56a95878adb42eddb9abd391884a41f  results/spectral/run.json
f02fb7b7c0e10b75e586f7af18654dbae6a179ffd98674dc82ac48e1f3ebadd1  experiments/spectral.py
78e85e5b4f45f46ece419640f2a6669cfb6be359983f53169f6f478314eaa27c  experiments/spectral_check.py
b7bde26e993d82a5bd37f22eaa58553621f4b156579e1372f9a7b97ddac1bbdf  experiments/windows.py
b3c865b828babe910829f4e40663965fd329f51da7aa49b9c7d8a96c7fa6ba75  experiments/windows_check.py
86f9d2dc43e5b29b5ec62a0f85c8fde478d06362070256c08f5506695837a78e  experiments/paired.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
a3bad8dd8e8ca7bb13e88fe836b2e9d21ea10fd891409aed45b633e0b7745b20  notes/2026-12-18-windows-plan.md
44e0636c693bdb6ad286b7af71da98d88acf248b7f03c5e8e391b14c51ac99c0  notes/2026-12-18-spectral-plan.md
c4f030d256ae89dda0f06c7c4861475a7ad2c7316d3e2a833ff05fe0e4ae1374  notes/2026-12-18-spectral.md
```
