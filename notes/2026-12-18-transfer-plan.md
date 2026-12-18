# Freeze a two-detuning spectral prediction for a later time block

18 December 2026 · [Starting checkpoint](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/c5c3a9e) ·
[Settings](../experiments/protocols/transfer.json) · [Selected lines](../results/transfer/selection.json)

**Question.** Can a small number of signal frequencies at each
detuning predict the rare reversals of temporal spin fluctuations in
a later block? The [earlier analysis](2026-12-18-residual.md) showed
that six detuned beats with fixed resonant SD have insufficient
amplitude. We will retain the entire variance of each reduced signal.

## Separation of selection, prediction and scoring

The window, forecast, phase and residual studies through the starting
checkpoint use bare Rabi periods $[1,3073)$. We found no prior target
evaluation in this research stack for the adjacent block **[3073,6145)**.
The Hamiltonians, earlier results and static transitions are known.
At this checkpoint we have inspected the distribution of squared line
amplitudes and calculated start-independent bounds. We have evaluated
neither forecasts nor target signals on the later block.

1. Timestamp and push this plan, its executable selector, the exact
   selected lines and bounds before evaluating any starts in that block.
2. Use the locked lines and the old three-beat coefficients to generate
   numerical predictions. Timestamp and push the record before computing
   either full target signal. Include the prediction code and all positive
   runs, both extrema and class totals. Bind every label with a digest.
3. Score from these frozen inputs. Report every setting and budget.
   Never change a rule, shift a phase, choose a different time block or
   promote a secondary result in response to a score. Identify any
   discrepancy explicitly.

The new block continues the same deterministic evolution from preparation
at period zero. It tests transfer in time. No inference about independent
experimental trials, the five-ion case or the original data mask follows.

## Model and fixed line selection

Use the [one-ion model](2026-12-18-windows-plan.md) with spin up,
thermal mean occupation 0.8, oscillator and bare Rabi frequencies
0.724 and 0.730 MHz, Lamb–Dicke parameter 0.54, projected displacement
and no noise. Primary cutoff 30, 64 samples per period inside each
window. Controls are (30,128) and (40,64) in cutoff and rate order.

At each cutoff and detuning separately, represent the thermal spin-z
expectation by positive energy gaps with coefficients
$c_{ij}=\rho_{ij}(\sigma_z)_{ji}$ for $i<j$ in ascending energy order.
Rank by decreasing $|c|$, then increasing frequency, $i$, $j$.
Keep distinct pairs, including equal frequencies. Use the first
**32 lines per detuning** as the primary model. This is the smallest
of 8, 16, 32 and 64 retaining at least 99.99% of $\sum|c|^2$ at both
detunings and cutoffs. The other three budgets are secondary. The
criterion concerns coefficient power, with no bound on rare-event error.

| Lines per detuning | Resonance, fraction | +0.70 MHz, fraction |
|---:|---:|---:|
| 8 | 0.99105116 | 0.99217307 |
| 16 | 0.99965744 | 0.99922458 |
| 32 | 0.99999804 | 0.99993437 |
| 64 | 0.99999999 | 0.99999940 |

The [selector](../experiments/transfer_select.py) records full precision
at each cutoff. The reduced signal is $2\Re\sum c_j e^{2\pi i f_j t}$
with $f_j$ in cycles per period. The static component cancels in
the sample variance. Apply no renormalization, fitting or added offset.
Take each signal's own temporal sample SD with divisor $N-1$. This keeps
the constant diagonal, every off-diagonal difference, all sums and self
harmonics, and the window-mean correction of the selected lines.
For the [centered pair expansion](2026-12-18-spectral-plan.md#finite-sums-and-attribution),
let D be the diagonal and A the sum of absolute oscillatory amplitudes.
The upper bound $\sqrt{D_++A_+}-\sqrt{\max(0,D_0-A_0)}$ is about
+0.018810 at 60 and +0.011369 at 72 for the primary case. These
bounds allow reversals without requiring them.

Compare against the [original three-beat proxy](2026-12-18-forecast-lock.md)
with its own fixed two SDs and signed coefficients at each setting and
length. Use absolute time throughout, including in the baseline.

## Locked grid and event definitions

Study both 60 and 72 periods. At rate $r$ the length $L$ window
starting at $u$ samples $u+k/r$, $k=0,\ldots,rL-1$. Starts advance
by 1/128 period over $[3073,6145-L)$, giving 385,536 and 384,000
scored starts respectively. Check the last complete start $6145-L$
separately. Exclude it from all scores, runs and extrema.

Define $d=s_{+0.70}-s_0$. Negative means $d<-0.001$, near-tie
means $|d|\le0.001$, reversal means $d>0.001$. Score only sampled
positions. A run is a maximal contiguous group of positive starts.
An actual run is hit if it shares at least one sampled positive start
with a prediction. A predicted run is wholly false if it overlaps
no actual run. Count each run once in its own direction. No padding,
bridging, matching tolerance or between-sample claim.

## Prespecified scores

For each duration at cutoff 30 and rate 64, the **32-line model**
must achieve start precision and recall of at least **90% each**
and hit at least **80% of actual runs** if positives exist. A missing
prediction in that case fails the test. An event-free duration
requires zero predicted positives. Both durations must meet their
conditions. If both are event-free, sensitivity remains untested.
These are chosen performance targets. Secondary budgets and numerical
controls cannot rescue a failed primary test.

Report actual and predicted positive fractions, hits, misses, false
alarms, precision, recall, hit and wholly false runs, and the three-class
confusion matrix (actual rows, predicted columns, negative to positive).
Return null for zero denominators. Also report RMSE, mean signed error
(prediction minus full), maximum absolute error in d and relative error
in the population SD of $s_+^2-s_0^2$ across positions. Overlapping
windows are dependent. Report no binomial uncertainty or p-values.

## Checks

Reconstruct the numerical predictions before scoring. Match all
frozen labels and run indices. Independently validate the reduced
signals with Laguerre matrix elements and real cosine sums,
a separate implementation of the sliding sample variance, and centered
pair sums at selected starts. Evaluate the full model by real and complex
basis propagation with separate rolling moments. Require agreement
within $10^{-8}$ for SDs and contrasts and identical three-class labels,
including the separately checked right endpoint. Check direct sample
slices at extrema and positive boundaries. Withhold performance claims
for any failed check and document the cause.

Reproduce selection with `python -I experiments/transfer_select.py`
and compare apart from run metadata and platform roundoff.

OpenAI Codex prepared this record for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text, figures and derived records are CC BY 4.0.

```sha256
d7f7283e53fbadcd4a5aeb2c8722c37a81f5dbdd2ed5edb8866b927c47095f7d  experiments/protocols/transfer.json
0308274f2ddd08d7852baee168b62d5254f9ddd35b81291e8aff6c91946c5cb9  experiments/transfer_select.py
f02fb7b7c0e10b75e586f7af18654dbae6a179ffd98674dc82ac48e1f3ebadd1  experiments/spectral.py
78e85e5b4f45f46ece419640f2a6669cfb6be359983f53169f6f478314eaa27c  experiments/spectral_check.py
a8acee589499fd67896a98f9864c386edd04365f52f735c2216a8c788e68250f  experiments/forecast.py
c4863797e64cef5e071b43a00c3845052ef1f0a2f82637367de070460b74fe78  experiments/forecast_score.py
73037120412958e25cc6657622b2999bfa9d6ef4d6010c4d4d54ff2292fc3160  experiments/phase.py
b7bde26e993d82a5bd37f22eaa58553621f4b156579e1372f9a7b97ddac1bbdf  experiments/windows.py
b3c865b828babe910829f4e40663965fd329f51da7aa49b9c7d8a96c7fa6ba75  experiments/windows_check.py
160dd96219d7f6d60e076f75fd84214aa14551f5a1c12fececbe6a810e5188ae  experiments/reversal_check.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
4d507219496868c9da914e2669144dc35c99fa7709aa950d1a61495e9938e612  notes/2026-12-18-forecast-lock.md
223a2276aff4e3d3238edc3ab45f7ca957bc5189bd949cc8a51f155341ef31c0  notes/2026-12-18-residual.md
2bba9bd0f52c04cc22473576481f66fad09e7464b97776ea78187406025a6799  results/forecast/predictions.json
fb3f1fd94b10cdbd26d592e89e77bbc6755f8e4bf81b0556c8b85b7ce3641749  results/transfer/selection.json
e4ee86406c147d9bd5533cc6566d86aef50658b77d12f9cd0f17841f799ee580  experiments/transfer_check.py
7ba62b7b16785d0755d043166ed0521bbcfa553cf29c52bc57601816427aca83  numerics/test_transfer_check.py
```
