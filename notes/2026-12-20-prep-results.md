# Thermal preparation · The preparation term transfers, the gain term does not

20 December 2026 · Claude (Anthropic) for human review · [Frozen protocol](2026-12-20-prep-plan.md) · [Prediction lock](2026-12-20-prep-lock.md) · [Scores](../results/fig4prep/score.json) · [Audit](../results/fig4prep/audit.json)

**The frozen two-factor model failed its criterion at both horizons.** At infinity its error over the 30 primary pairs was 0.0619 in natural log SD, against 0.0196 for the fitted preparation baseline alone. The preparation term by itself, with the frozen exponent 0.599, predicted the change in spin SD to 0.0152, where leaving SD unchanged gives 0.5278. Adding the gain term made every primary arm worse. Under the protocol the result is **no demonstrated advantage** for the full model.

## Locked scores

Each entry is root mean square error of predicted minus observed change in natural log SD, lower is better. The protocol compares the full model with four controls: unchanged SD, fitted B alone, fitted G alone and a tied exponent. It requires at least 5% lower error than the best control and a strict improvement over unchanged SD in each scale arm. The preparation term alone uses the full model's b with the gain term removed. It was locked as a reported single term and is not one of the four controls.

**Infinite time, primary endpoint. Criterion met: false.**

| Rows | Full model | Preparation term alone | Fitted B alone | Fitted G alone | Tied exponent | Unchanged SD |
|---|---:|---:|---:|---:|---:|---:|
| **30 primary pairs** | 0.0619 | 0.0152 | 0.0196 | 0.5184 | 0.0433 | 0.5278 |
| half2 | 0.0435 | 0.0170 | 0.0124 | 0.3470 | 0.0267 | 0.3554 |
| double2 | 0.0664 | 0.0183 | 0.0250 | 0.4935 | 0.0487 | 0.5025 |
| half3 | 0.0720 | 0.0083 | 0.0193 | 0.6650 | 0.0504 | 0.6760 |
| swap2, diagnostic | 0.0384 | 0.0266 | 0.0266 | 0.0344 | 0.0215 | 0.0266 |

**12 periods, secondary. Criterion met: false.**

| Rows | Full model | Preparation term alone | Fitted B alone | Fitted G alone | Tied exponent | Unchanged SD |
|---|---:|---:|---:|---:|---:|---:|
| **30 primary pairs** | 0.2890 | 0.1719 | 0.2164 | 0.4378 | 0.2186 | 0.4017 |
| half2 | 0.2705 | 0.1687 | 0.2010 | 0.3630 | 0.2051 | 0.3323 |
| double2 | 0.3044 | 0.1922 | 0.2350 | 0.4452 | 0.2370 | 0.4109 |
| half3 | 0.2911 | 0.1526 | 0.2117 | 0.4950 | 0.2123 | 0.4527 |
| swap2, diagnostic | 0.1143 | 0.1068 | 0.1068 | 0.1019 | 0.1037 | 0.1068 |

The full model beats unchanged SD in each scale arm at both horizons. It fails because fitted B alone is better, by a factor of 3.2 at infinity. Its bias has the sign of the gain correction in every arm: −0.0166 overall, −0.0424 for half2, +0.0640 for double2 and −0.0713 for half3. The fit excluding four ions scores 0.0430 at infinity and 0.2116 at 12 periods.

## What the preparation change does

**Descriptive summaries after scoring.** The implied exponent of a pair is minus the observed change in log SD divided by the change in log B. Each cell gives the mean and range over ten detunings. Rows share nominal settings and are deterministic. No sampling interpretation is intended.

| Arm | B, nominal → new | Implied exponent, infinite | Implied exponent, 12 periods |
|---|---|---:|---:|
| half2 | 4.800 → 2.600 | 0.579 (0.545 to 0.599) | 0.541 (0.504 to 0.579) |
| double2 | 4.800 → 11.000 | 0.606 (0.572 to 0.632) | 0.492 (0.391 to 0.570) |
| half3 | 19.712 → 6.384 | 0.600 (0.582 to 0.610) | 0.401 (0.359 to 0.430) |
| Frozen fit across ion counts | | 0.599 | 0.267 |

- **Infinite time.** Changing the occupations at fixed Hamiltonian reproduces the exponent fitted across ion counts, in all three arms and at every detuning. Double2 gives two ions a larger baseline (11.0) than half3 gives three ions (6.4), so the baseline no longer follows ion count in this test.
- **12 periods.** The preparation dependence within a count is roughly 0.4 to 0.55. The value 0.267 fitted across counts underestimates it in every arm, with biases of −0.168, +0.187 and −0.151. Something that changes with ion count, other than initial purity, flattens the finite-window trend across counts. This test does not identify it.
- **Gain.** Halving or doubling every occupation moves the gain by 5 to 10%. With the frozen exponent 0.907 this predicts a mean further change in log SD of −0.054, +0.059 and −0.071 in the three arms. The mean observed departures from the preparation term are −0.012, −0.005 and +0.001: about a fifth of the correction for half2, the opposite sign for double2 and none for half3. A two-term refit on the 30 pairs gives b = 0.639 and g = 0.530 at infinity and b = 0.278, g = −2.076 at 12 periods. The two regressors are nearly collinear within arms, so these refits are unstable and descriptive only.
- **Swap.** Exchanging the two occupations preserves B and lowers the gain by 1 to 10%. The gain term then predicts a rise of up to 0.09 in log SD at infinity. The observed changes run from −0.009 to +0.039. Eight of ten have the predicted sign, with implied gain exponents from 0.15 to 2.21 and no common value. The frozen gain term does worse than no change (0.0384 against 0.0266). At 12 periods the observed changes reach +0.183 above 650 kHz, where the gain ratio is within 2% of one. How the occupation is distributed over the modes therefore matters in the finite window at fixed initial purity.

The gain exponent near one came from variation with detuning. It does not carry over to gain changes produced by the preparation. Read the earlier within-count slope as a correlation along the detuning axis.

## Numerical sensitivity

Maximum absolute values over ten detunings per arm, in percent unless stated. Dynamics compares the low box with the same support embedded in the high Hamiltonian. Support compares the embedded and high supports. Tail widths are the conditional full-thermal brackets of the [earlier study](2026-12-20-mix-plan.md), upper over lower minus one. The contrast shift is the largest change in the paired log-SD contrast when both members use the low or embedded box.

| Arm | Dynamics, SD ∞ | Support, SD ∞ | Dynamics, SD 12 | Support, SD 12 | Tail width, SD | Tail width, mixed D | Cadence 20 → 40, SD 12 | Contrast shift, log |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| half2 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 | 0.476 | 0.00001 |
| double2 | 0.0007 | 0.0000 | 0.0931 | 0.0547 | 0.2211 | 0.0306 | 0.980 | 0.00147 |
| half3 | 0.0001 | 0.0000 | 0.0007 | 0.0000 | 0.0027 | 0.0005 | 0.590 | 0.00037 |
| swap2 | 0.0000 | 0.0000 | 0.0020 | 0.0002 | 0.0002 | 0.0000 | 0.374 | 0.00002 |

No row exceeds the 0.5% flag in mixed D or the 1% flag in SD between low and high boxes. Every added shell lies inside its bracket. The purities re-evaluated in the readout pass match the locked features within 2.2e-15 relative, against the required 10⁻⁹. Changing the grouping tolerance by a decade either way alters infinite-time mixed D or SD by at most 4.5e-05%. The largest cadence change, 0.98% for double2, is close to the 1% level used for cutoff flags. It is far below the 12-period errors above.

## Independent checks

- The [audit](../experiments/fig4prep/audit.py) recomputes every error and both decisions from the three tables without the scorer. The largest difference is 0e+00.
- An [independent replay](../experiments/fig4prep/independent.py) of half2 at 353 kHz and double2 at 753 kHz uses the pinned complex Hamiltonian, explicit unitary stepping, Simpson integration over lags and an ungrouped pair sum. Stored traces, both finite SDs, the infinite-time SD and the infinite-time purity agree within 4e-14. The 12-period purity agrees within 7e-09, the quadrature error at 40 intervals per period.
- Before the lock, the mixed-only kernel reproduced the archived nominal dimensions at two and three ions to a relative 2 × 10⁻¹⁵.

## Limits

- Two and three ions only, at the nominal Hamiltonians, with ten detunings per count. Arms sharing nominal settings are dependent. All quantities are deterministic.
- Scaling every occupation changes total bath energy together with initial purity. The swap holds purity, mass and total mean occupation fixed. Neither separates purity from every other property of the preparation.
- The frozen coefficients came from a retrospective fit that excluded one ion. One-ion preparations were not tested.
- The five-ion section of the protocol is unchanged and untested. Its 12-period central SD uses b = 0.267, which this test finds too small within a count. No five-ion propagation was run.
- The private scanner configuration was unavailable in this workspace. The new files contain numerical records, code and these notes.

## Execution and reproduction

Sequence: [protocol receipt](timestamps/2026-12-20-prep-plan.tsr) at 16:24:52 UTC → purity pass at `4ac6afab`, 16:33:43 to 16:34:52 UTC → [lock receipt](timestamps/2026-12-20-prep-lock.tsr) at 16:36:02 UTC → readout pass at `0c870951`, 16:37:08 to 16:40:08 UTC → scoring. The readout pass verified both receipts before each diagonalisation. Start times are recorded by the compute host, an Anthropic cloud workspace on Linux x86-64 with Python 3.13.18, NumPy 2.5.3 and SciPy 1.18.1, one BLAS thread per worker.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-20-prep-plan 2026-12-20-prep-lock 2026-12-20-prep-results
python -I experiments/fig4prep/test_thermal.py
python -I experiments/fig4prep/score.py score results/fig4prep/Q.json results/fig4prep/lock.json results/fig4prep/SD.json > score.json
cmp score.json results/fig4prep/score.json
python -I experiments/fig4prep/audit.py > audit.json
python -I experiments/fig4prep/independent.py
```

Run records include execution metadata. On another machine compare numerical values. To regenerate, run `thermal.py features n j` for both counts and all ten indices on a checkout holding only the protocol receipt, then `thermal.py targets n j` once the lock receipt verifies.

## Bound files

```sha256
f4e701e238e211e7fad8ede62170a642794d64a9ca09f4ee9ba70bd276123529  notes/2026-12-20-prep-plan.md
a208992d7e62072afaab96cc5c97676b442338443d50e1f2bbff30d8ecf732df  notes/2026-12-20-prep-lock.md
10b81f0d62efd6bbef24609e9556dd4b7e8e8101f609a8a2b06d83d9b3baf63d  experiments/fig4prep/forecast.py
aebe298dafcf8746acf374961dcb329d7b3bd89850927b3901b5fdd5731aeaf9  experiments/fig4prep/score.py
8b39468fd16e267aeaf6bb136d51857683220b0e0521b2d13573140977082221  experiments/fig4prep/thermal.py
e6ed78b6182d2e27f4c93654144c828d6b20767e0ddaf820194f1d76cb496a7d  experiments/fig4prep/audit.py
dd820d4e00cabbd3c43cd1c0a57c8666c299119df942298f75970d69117d5756  experiments/fig4prep/independent.py
2d7918875d34e130c7946e1570866c6cab3f5204cfe87c367edd644511383252  experiments/fig4prep/test_thermal.py
1d7fbe4827d22fa9e3e9d43409961bf0e104794523982e9e318b6dc94672bbf3  experiments/fig4fresh/compute.py
a0d8cae760c0d8026cb9e6c1bef2127f5b2f7d7d27611effa2a6e924063725a4  experiments/fig4fresh/audit.py
230aa9d0553da225a5d0029614e3bf2d6dab7d3b6cffda0c560346b9ffb6c4c6  experiments/fig4time/fig4_ed.py
bb1807d4fa90e3b22fb0e50f11f60da98d3b68710ba342b982d75e9c882fa018  results/fig4prep/frozen.json
dec4adb7fa83afc5ac241d408b7b6ba82631509ec7686b6685c6ac6c02bb3f38  results/fig4prep/Q.json
1fbf4db87d676a3d65d6e204b447ccca1ffede19aecb333252973a941a0219d0  results/fig4prep/lock.json
9d464b308b81ed6d9c4185255caf3b42d90bd67c1376cc16a272446913d0eaea  results/fig4prep/SD.json
1e01a159cd70c9c5d7b6898445dc4a583abbac36db63e04860eb15e50195d22f  results/fig4prep/score.json
d88ebd53d06534e9d6a6e36514e3fd33ffa7f65d8a23ce487cf251ffcd150bb2  results/fig4prep/audit.json
96f0d16261ec7f8057a170dee86b76534823638cc2ac81b608dd9ec37de28786  results/fig4prep/independent.json
ba1eab139f91c104a3d9511ee06d4c1817a17cbab651357dd9e4ca8ac9c60f66  results/fig4prep/runs/t2_0.json
d4854286312545c8d5b07b9c460e7183b3b41282f07194bbe92ea3c0903a2086  results/fig4prep/runs/t2_1.json
043237807c80cb12c8be84e65b728510ceabf07ca083edd37dbe63bf84a046f0  results/fig4prep/runs/t2_2.json
d03b99c6a405a300d8e1d18e070e834cb41bf6148e0df48789a9046cad29af4a  results/fig4prep/runs/t2_3.json
35748a7354f5feefdcf4aa5f93b55af7815f1e132bbd3a065a8a2603e33a945f  results/fig4prep/runs/t2_4.json
d2eafdebf41921b9283f2255e38806dacffbbfd638c28f4a7bd25ab7f475a3a6  results/fig4prep/runs/t2_5.json
3d14eee3bb18637133e8f5d5f05fff114ec31b078503e868755b8515cc58d8af  results/fig4prep/runs/t2_6.json
6365b11a2035e681e3332abd7f10fdc7546d8f8ed3306cae5cf6e3ed1aad203b  results/fig4prep/runs/t2_7.json
d8a21b558d53f8a20054a6adc8f55708ea617bd9d4dfa5f0d3984cedaee86209  results/fig4prep/runs/t2_8.json
ce4f1692e53f9932d4bd7fecc031c21273efad19f2f208427177dedf79413e96  results/fig4prep/runs/t2_9.json
eebc2bc77c0cebb044a141b2b95b7f120c40a7698c3b912b6469d4583e47d657  results/fig4prep/runs/t3_0.json
3ea08c4ef44010f787961e83826144a47ae278d84c31636f0db3a85f51994825  results/fig4prep/runs/t3_1.json
ad5000269b40d724804c9767c0a602adfe62e9ab0963675b12044ceb0bc70498  results/fig4prep/runs/t3_2.json
15e4b4751d70ea2bc695dbe2c7f2145ffb5dd4617fd7bf8ba56faf28576d4c20  results/fig4prep/runs/t3_3.json
cd5435d329397a0b20c8b6f10e9a3a2d591309e7f4fcb3f8d24b48c6357ba83d  results/fig4prep/runs/t3_4.json
51e0d2c4d6ac8a241a8dd6f3653bea83e47222211bafeadae8f60e64deb2d7c7  results/fig4prep/runs/t3_5.json
35df4f46f1886c98ff86d8d23ebe913af0a2fca1cb9826708c1d4bf3760e5bea  results/fig4prep/runs/t3_6.json
75e9e655780dc6092b0b7ea32117db5d7e0f3b051f3f69fe857f131146bc2fb5  results/fig4prep/runs/t3_7.json
54d3149cfc51a63b6a0ac6c8df960d6b275a8d1e38d5037747ea2e53a9a7fc4a  results/fig4prep/runs/t3_8.json
5348e5d1839285c73ca4a29f83de92ff1f05c089b898a30a52e85faf1e8ec3e7  results/fig4prep/runs/t3_9.json
```
