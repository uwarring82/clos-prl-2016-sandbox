# Does early information improve a forecast of the spin fluctuations?

19 December 2026 · OpenAI Codex for human review · Two-ion simulation

**The early information ratio missed the prespecified performance target.**
Adding it to log effective dimension and detuning lowered mean absolute
error (MAE) by 0.000312, or 1.13%. We required a reduction of at least
0.002. After adding early spin fluctuations and the thermal imbalance
to the baseline, the ratio increased MAE by 0.000022.

[Design](2026-12-19-spin-plan.md) · [Prediction lock](2026-12-19-spin-lock.md) ·
[Forecasts](../results/spin-prediction/forecasts.json) ·
[Targets](../results/spin-prediction/targets.json) ·
[All errors and scores](../results/spin-prediction/scores.json)

## Scope and separation

The seven-detuning pilot suggested a strong association between R and
the effective dimension of [Clos et al., Eq. (5)](https://arxiv.org/abs/1509.07712v2).
Here we asked whether R adds useful information about a **later** spin
observable at previously withheld detunings and preparations.

$$
R=\frac{\sum_t [I(S:M_1)+I(S:M_2)]}{\sum_t I(S:M_1 M_2)}.
$$

All terms refer to the early window [1,5) in bare periods. Both sums use
the same time samples. This ratio can exceed one when information is
redundant. The target is the sample standard deviation of spin z over
[15,35). The primary calculation retains levels 0 through 16 in each
mode and samples eight times per period. The bare spin–Fock convention,
end-ion approximation and Hamiltonian are fixed. These are deterministic
calculations. No experimental data entered the fit.

The [protocol](2026-12-19-spin-plan.md) was pushed at `264672367e28`
before computing the 32 training cases and 16 test feature sets. The
[lock](2026-12-19-spin-lock.md) at `5a8086ed78a2` fixed all 240 numerical
predictions before propagation to the held-out late times. Both stages
have separate DFN receipts. No settings, windows, scores, thresholds or
cases were changed. Every fitting and test row was retained.

## Held-out performance

All errors are in spin projection units. Bias means prediction minus target.
The static model uses log effective dimension and detuning. The adjusted
model also includes early spin SD and the signed occupation difference.
The spin-only model uses early spin SD as its sole predictor.

| Predictors | MAE | RMSE | Bias |
|---|---:|---:|---:|
| Static | 0.027602 | 0.052235 | −0.016215 |
| Static + R | 0.027290 | 0.052085 | −0.016148 |
| Spin only | 0.028868 | 0.034178 | −0.000920 |
| Adjusted | 0.021640 | 0.037568 | −0.010758 |
| Adjusted + R | 0.021662 | 0.037562 | −0.010756 |

Primary MAE improved in both preparations, by 0.000375 for (0.3, 0.8)
and 0.000248 for (0.8, 0.3). Six of eight paired detunings improved.
Both consistency conditions passed. The gain was below the required
maximum of 0.002 and 5% of the baseline MAE. Numerical controls cannot
rescue this result. The adjusted comparison lost in both preparations
and improved in only two blocks. The small adjusted RMSE improvement
cannot replace the locked MAE criterion.

| Detuning (MHz) | Late SD (0.3, 0.8) | Late SD (0.8, 0.3) | Static MAE gain from R | Adjusted MAE gain from R |
|---:|---:|---:|---:|---:|
| 0.16 | 0.189035 | 0.194459 | +0.0004409 | −0.0000275 |
| 0.43 | 0.185070 | 0.192796 | +0.0000853 | −0.0000022 |
| 0.72 | 0.177863 | 0.186245 | +0.0003882 | −0.0000285 |
| 0.87 | 0.167790 | 0.161365 | −0.0002321 | −0.0000507 |
| 1.06 | 0.160965 | 0.166288 | +0.0009898 | −0.0000580 |
| 1.36 | 0.112366 | 0.119273 | −0.0004258 | +0.0000173 |
| 1.67 | 0.262092 | 0.243593 | +0.0000862 | +0.0000414 |
| 1.97 | 0.069620 | 0.052416 | +0.0011611 | −0.0000680 |

**Post hoc diagnostic.** The two rows at 1.67 MHz account for 64.8% of
the static model’s total absolute error. It underpredicts both targets by
more than 0.13. The gain from R in that block is only 0.000086. That
specific failure merits investigation. The cases remain in every score
and should be treated as development data in future work.

## Numerical checks

Positive gain means lower MAE after including R. Maxima compare all
48 matched cases to the primary setting. Grids are half-open.

| Cutoff, samples/period | Static gain | Adjusted gain | Max change in R | Max relative change in effective dimension | Max change in target |
|---|---:|---:|---:|---:|---:|
| 16, 8 | +0.0003117 | −0.0000220 | — | — | — |
| 12, 8 | +0.0003070 | −0.0000266 | 0.0001212 | 0.001706 | 0.0000612 |
| 16, 16 | +0.0002516 | −0.0000633 | 0.0015493 | 0 | 0.0008541 |

Maximum differences are rounded up. Both controls keep the primary gain
positive and within half its primary value. The adjusted gain stays
negative. Retained initial mass spans 0.99999696–0.99999972 at cutoff
16 and 0.99993956–0.99999013 at 12. These checks cover this family only.

- The complex explorer reference checked every early spin, MI sum and
  joint MI against real-gauge propagation. Maximum difference 1.71e-13
  or less. The pinned spectral spin solver checked every late sample
  within 1.27e-12. The two implementations share the Hamiltonian.
- An independent augmented least-squares replay recovered all 240
  predictions within 3e-16. The automated test allows 1e-12 for library
  differences and also rechecks the protocol split and score tables.
- Review found no leakage between held-out targets and training. The
  observations share a Hamiltonian and paired preparation structure.
  We make no claim of statistical significance or experimental validation.

## Reproduction and handoff

The [reproduction guide](../results/spin-prediction/README.md) lists the
commands and saved tables. Preserve the negative decision and the
separate timestamped checkpoints. The ratio is a descriptive diagnostic.
These results do not rule out a different predictor or model class.
The next step is a separate, explicitly retrospective diagnosis of the
1.67 MHz block, followed by a fresh frozen test if warranted.
See the [handoff](2026-12-19-spin-handoff.md).

Code MIT. Note and derived data CC BY 4.0. DFN timestamps document
existence of the bound bytes by issuance. They do not certify correctness.

## SHA-256 manifest

```sha256
831c92c92992ea9e8e274f9303d8fffdd49eb5263739d85f14e100b53f87e8e4  notes/2026-12-19-spin-plan.md
3e1a1b97ef50b9158d5de0705158d9c1f98581cc7925d9cb82fafa2b6de47538  notes/2026-12-19-spin-lock.md
4a61a9e1a516184f1e4ca00f09560b0e1c13c488f23b90b9d399e30f71cbbc96  notes/2026-12-19-spin-handoff.md
67f93405b01427b1baa08d2727864239b16b60bd9d96d01045346941016cdbcc  experiments/protocols/spin_prediction.json
31bf6d58d6f60bd39ab5efee9571acdb938426edd36f8ad08e681e2d449f6732  experiments/spin_predict.py
1258f18fc1c2eb4ada4bfb3ac03d4b9889769620769508972c6e4406e3cdf3e9  experiments/spin_targets.py
e3dc566939d0871a6bb2dbb2cf2a1e3c00f0cea61bf3f4c5029451487d67ff60  experiments/spin_score.py
e5e995d6487c6682e5abdc0f6a760f62a3a2a528dc47386bd9684dedaf52e052  experiments/spin_compare.py
cd5dfac0645a6a458aec2cf0af434057243dff7f4275aa5eb26217e1d70cdbcd  experiments/test_spin_prediction.py
9e75b92742e2f5fd7b909c7eba9065b34a0286e4749f9b3ca78ce07e93e46606  results/spin-prediction/README.md
3aaf52c478e06b0b706a3dcd4e6c6b86220cd131606123aaa5fa8808f68aecaf  results/spin-prediction/forecasts.json
42c244fbcce5f6cf943b66a447d67630246dc115da01ebfcc7a20b33c3274417  results/spin-prediction/targets.json
a78198cd396d23838a897e99d51691cc4b9b0d5d1095d418287d6adedbc12ecc  results/spin-prediction/scores.json
1e79682849ea82a672794c514f2c10783b447f4087e65288223a71b721c4224b  .github/workflows/spin-prediction.yml
```
