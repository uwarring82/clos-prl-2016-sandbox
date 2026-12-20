# Mixed dimension predicts spin fluctuations better on fresh detunings

20 December 2026 · OpenAI Codex for human review · [Protocol](2026-12-20-mix-plan.md) · [Prediction lock](2026-12-20-mix-lock.md) · [Scores](../results/fig4fresh/score.json)

**The mixed dimension won the prespecified comparison.** On 20 fresh two- and three-ion detunings it reduced log-SD prediction error by 50.85% at infinity and 32.38% over 12 periods. It beat the component predictor in each count and the combined training-mean baseline. Interpolating log SD directly in detuning did substantially better still. The result supports mixed overlap as a target for solver development. It leaves open whether the dimension adds predictive information beyond detuning.

![Dense ED spin SD and frozen forecasts by detuning for two and three ions at infinity and over 12 periods](../results/fig4fresh/forecasts.png)

## Prospective scores

Each entry is root mean square error in natural log SD, lower is better. The two dimension models have identical parameter counts, with an intercept per ion count and a common free exponent. Both control models use only the 16 earlier settings. The training range contains all test points.

| Horizon | Ions | Component | Mixed | Count mean | Detuning interpolation |
|---|---|---:|---:|---:|---:|
| Infinite | 2 | 0.10442 | 0.06314 | 0.10454 | 0.00567 |
| Infinite | 3 | 0.09409 | 0.02806 | 0.09490 | 0.01104 |
| **Infinite** | **Both** | **0.09939** | **0.04885** | **0.09984** | **0.00878** |
| 12 periods | 2 | 0.20703 | 0.13685 | 0.21013 | 0.01024 |
| 12 periods | 3 | 0.13909 | 0.09857 | 0.13727 | 0.04887 |
| 12 periods | Both | 0.17636 | 0.11925 | 0.17748 | 0.03530 |

The low and bridge boxes give the same winner at both horizons. The alternative pooled mixed model scores 0.06090 at infinity and the fixed-half mixed model 0.06710. The mixed model better tracks the decline at three ions. At two ions it places the infinite-time minimum too far to the right. At 12 periods it misses the upturn at large three-ion detuning.

## Does the exponent transfer?

**Descriptive refits after scoring.** Each row uses only the 20 new high-box settings. Parentheses give naive OLS standard errors. The test points are deterministic, with only 1.31-fold and 1.37-fold variation in infinite-time mixed dimension within the two counts. No independent sampling interpretation is intended.

| Matched horizon | Dimension | Within | Pooled | Two ions | Three ions |
|---|---|---:|---:|---:|---:|
| Infinite | Component | 0.099 (0.219) | 1.121 (0.101) | 0.096 | 0.100 |
| Infinite | Mixed | 1.087 (0.143) | 0.621 (0.021) | 1.216 | 1.008 |
| 12 periods | Component | −0.234 (0.534) | 0.903 (0.230) | −0.561 | 0.224 |
| 12 periods | Mixed | 1.789 (0.380) | 0.329 (0.056) | 2.512 | 1.291 |

The [retrospective 1–4 fit](../results/fig4fresh/refit.json) had mixed exponents 0.600 within and 0.599 pooled. Even the archived 2–3 subset split at 0.959 versus 0.623. The fresh grid preserves the pooled value near 0.62, while the within-count slope is steeper. It does not test the four-count fit on new one- and four-ion settings. The window also matters. Changing both coordinates to 12 periods shifts the mixed slopes in opposite directions.

## Numerical sensitivity and support

The [audit](../results/fig4fresh/audit.json) separates dynamics (bridge / low − 1) from preparation (high / bridge − 1). The bridge evolves the smaller thermal support in the larger Hamiltonian. Every term below uses original thermal weights. Values are maximum absolute percentages over ten detunings per count.

| Ions | Horizon | Dynamics, mixed D | Added support, mixed D | Mixed D tail width | Dynamics, component D | Dynamics, SD |
|---|---|---:|---:|---:|---:|---:|
| 2 | Infinite | 0.0000174 | <0.000001 | 0.000043 | 0.00521 | 0.0000028 |
| 3 | Infinite | 0.00596 | 0.0000424 | 0.08203 | 0.59295 | 0.000884 |
| 2 | 12 | <0.000001 | <0.000001 | 0.000043 | 0.000208 | 0.00136 |
| 3 | 12 | 0.000075 | 0.0000431 | 0.08028 | 0.03557 | 0.04058 |

Tail width is upper / lower − 1 at fixed dynamics. All added shells lie in the prescribed brackets. The combined raw component change at three ions and +0.903 MHz is 0.6121% of the high value at infinity (0.5848% normalised). Hence even here a blanket 0.5% convergence assertion would be too strong. No setting was dropped. Changing the grouping tolerance by a decade alters any reported infinite-time dimension or SD by at most 0.00032%. Doubling the high-box sampling rate changes 12-period SD by at most 0.654%.

An additional, post-lock bound tightens the finite component bracket. For an initial Fock vector, the norm of the Hamiltonian after subtracting its bare diagonal energy, **acting on that vector**, is at most half the drive in frequency units. The off-diagonal displacement is a projection of a unitary. At lag u in periods the leakage amplitude is therefore at most πu. Integrating the return lower bound 1−π²u² only up to 1/π gives $Q(T)\ge 4/(3\pi T)-1/(2\pi^2T^2)$ for $T\ge1/\pi$. Divide the omitted mass by this bound to obtain a finite upper increment. The infinite-time component tail remains open outside a finite box. This diagnostic did not enter scoring.

## Matrix-free mixed overlap

After scoring, [the benchmark](../experiments/fig4fresh/mixed.py) propagated each retained spin-up Fock column once, using thermal weights on both initial and final indices. At +0.70 MHz and six periods **all eight comparisons** passed against complex dense ED. Maximum lag discrepancy divided by the zero-lag overlap was 1.07 × 10⁻¹³ or less. The maximum relative integrated purity error fell from 3.29 × 10⁻⁷ or less at 20 intervals per period to 2.01 × 10⁻⁸ or less at 40. Maximum column norm-squared drift was below 1.55 × 10⁻¹³. No refinement was needed.

| Ions | Initial total caps | Dynamics cutoffs | Retained mass | Maximum fixed-support change in Q | Purity lost with self returns alone |
|---|---|---|---|---:|---:|
| 2 | 5, 6 | 6, 8 | 97.77–98.89% | 0.0071% | 19.8% |
| 3 | 3, 4 | 4, 5 | 72.13–82.70% | 0.2414% | 33.7–34.7% |

The [lag records](../results/fig4fresh/mixed.json) include both reference curves and the diagonal-only control. The control omits transitions between different prepared Fock states. It is also distinct from the component dimension, which averages **after** individual inversion. The checks establish numerical agreement on deliberately small supports. They give no five-ion convergence or cost guarantee.

## What the bound says

For distinct energies the dephased thermal state has purity equal to the sum of squared energy populations. With nondegenerate nonzero gaps, [Short, Theorem 1, Eqs. (2)–(4)](https://arxiv.org/abs/1012.4622) gives $s_\infty(\sigma_z)\sqrt{D_m}\le1$. The proof covers mixtures by purification. The same product results from our raw convention because the mass factors cancel. For degenerate energies the theorem uses the squares of **total energy-block populations**, which can differ from the purities of the dephased blocks. Numerically grouping near-coincident gaps does not prove exact nondegeneracy.

An upper bound allows arbitrary variation below it. [Short and Farrelly, Theorem 1, Eq. (4)](https://doi.org/10.1088/1367-2630/14/1/013063) retain the infinite-time energy dimension and a gap-density factor for continuous finite-time deviations about the infinite-time mean. This gives no exponent for sampled SD against D(12).

[Clos et al., supplement p. 9](https://arxiv.org/abs/1509.07712) already discuss the mixed definition. A stationary, uncoupled thermal preparation can have large inverse purity solely from mixing. For spin up and independent geometric modes this baseline is ∏(1 + 2 n̄ᵢ), while component participation equals one when each prepared vector is stationary. Equation (5) isolates participation of the prepared components. The two definitions serve different questions. Predicting thermal spin SD would not by itself justify replacing the published coordinate.

## What changes at four ions

The [earlier criterion](2026-12-20-fig4-return.md) stands. It asked whether **renormalised** dimensions stabilise across two increments. For 7→8 and 12 periods the squared mass ratio predicts a +1.26454% shift in mixed D if raw purity remains constant. The [nine records](../results/fig4return/score.json) show +1.2563 to +1.2588 percentage points from the ensemble and +0.0030 to +0.0179 from changing dynamics on the original support. Total change is +1.2618 to +1.2746%. The decomposition changes with the order of the two operations.

A constant offset in log D cancels under within-count centring. The largest absolute centred change is 0.000084 at 12 periods. At infinity the mixed dynamics term extends from −0.0694 to +0.1790 points and the largest centred change reaches 0.00150. These are coordinate diagnostics. There is no matching SD at cutoffs 7 and 8 here.

For component D at infinity the dynamics term alone contributes +2.40 to +6.43 percentage points. Keep this four-ion proxy for the historical coordinate labelled box-sensitive. Stop the dense sweep here. Finite-lag propagation cannot supply the infinite-time limit without additional spectral assumptions. The projected exponential also differs from the historical polynomial.

The proposed total-excitation cap of 16 retains **99.92145%** of the four-ion thermal mass in 9,690 spin-inclusive basis states, against 99.38138% in 13,122 for the cutoff-8 box. The [combinatorial check](../results/fig4fresh/refit.json) sums the geometric weights. Using this set as a propagation basis would still require an independent dynamics test.

A further [exact thermal sum](../results/fig4fresh/support.json) gives omitted Hilbert–Schmidt norms 1.367 × 10⁻⁵ and 4.224 × 10⁻⁴ respectively. As an illustration, at the same raw mixed dimension of 200 the conditional bracket width would be 0.0387% versus 1.1982%. This is support arithmetic only. A useful next test would hold initial support fixed, enlarge the propagation basis separately and benchmark the mixed cross terms before sampling them at five ions.

## Reproduction and chronology

The feature pass started at 15:46:04 UTC after the protocol timestamp. The DFN prediction lock at 15:48:45 preceded all spin readouts. At revision `76592a15904b`, targets ran from 15:49:13 to 15:52:12 UTC including scoring, followed by the overlap benchmark at 15:52:22–26 UTC. Up to three single-threaded workers used Linux x86-64, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. All 240 recomputed dimensions agree within 2.45 × 10⁻¹⁵ relative. A separate QR fit reproduces all 960 forecast entries and 144 errors within 2 × 10⁻¹⁵ absolute. This cross-check uses the same archived simulations.

See the [protocol](2026-12-20-mix-plan.md) for a full ED replay. The following checks replay the analysis from stored data and rerun the small overlap benchmark.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I tools/verify_notes.py 2026-12-20-mix-plan 2026-12-20-mix-lock 2026-12-20-mix-results
p=experiments/fig4fresh
python -I "$p/audit.py" verify
python -I "$p/independent.py"
python -I "$p/support.py"
python -I "$p/verify_mixed.py" results/fig4fresh/mixed.json
python -I "$p/plot.py" forecasts.png
```

## Bound files

```sha256
85c3b3e900c3a06b81830d0a3dc931047f6f95b697abdc07227cbcb2f474993d  notes/2026-12-20-mix-plan.md
ceff127f7213d3caf92faefb8d9b2ea77c0f7048357d742d88a5f7c34471cef1  notes/2026-12-20-mix-lock.md
a0d8cae760c0d8026cb9e6c1bef2127f5b2f7d7d27611effa2a6e924063725a4  experiments/fig4fresh/audit.py
a41676e5b3f70370c9c59e31d773cbf540209281184fb43d32b7422e1f500254  experiments/fig4fresh/independent.py
dd63fcef76a71aa641e834d793878040160b55146aae690c7727cb95e60951f8  experiments/fig4fresh/support.py
cc7ceddcc32daa419fafcc86f1b48d75e9a41b2e14e5030b0d1f628b43f8e9f3  experiments/fig4fresh/plot.py
d82c3e9b2483ef53575b8b27a1963e7d51e95150782f44ea8a7333eac86f5a6f  results/fig4fresh/predictions.json
4ccf49f51cd644ccb47ddc072b73da660d9f2aaa3b90179159d07c4810cfca76  results/fig4fresh/score.json
d01f28ff123119a02a1099ca73b98f09426bd2ab1fb0ffafd2fbaf67877d1139  results/fig4fresh/refit.json
f114936f03f672382cce70c3dae8774feb678774237fddd0274d8fc1c09848d1  results/fig4fresh/audit.json
62bcb97b1e85bccf014c7845a2f6dd77f607e9b7c5df17b0d4f055a038487212  results/fig4fresh/mixed.json
73d2a54667675635774920ba720817620084a2042a9480b5bb15372b0531865f  results/fig4fresh/support.json
06af16e53876a8b83b8dec5c26fea1b73db6f5bf279ea7d8cd18926b7ee1d9dc  results/fig4fresh/forecasts.png
d5dccd58e1040fd503228619ea579366d5726e7907642d8aa2b76dd2d495f712  results/fig4fresh/runs/t2_0.json
2c7a5ec9083290be1d0a8d5a47b5df29fa100d76129e33982c8876c67017cdd1  results/fig4fresh/runs/t2_1.json
426aea5eda4dd4cf3d942dd679b5ea1a3dc7c8351e865a0bce99aac2513cf4d2  results/fig4fresh/runs/t2_2.json
4b4230bd540d98f0a17529ee04d5d24da94d1dcc6a6c483486136b4c780b4e50  results/fig4fresh/runs/t2_3.json
a74b6b46151b3669409733b45d528309a7e29192edb201df7263e7bbf617b412  results/fig4fresh/runs/t2_4.json
34734cb63ed92c2774ebded602b42b569a33faa3cb4415d078f51c65b65a6c4c  results/fig4fresh/runs/t2_5.json
d2faef6bbaf0dada442937cc4d479b29c327f5fa18b6030460ce3752b5b0787a  results/fig4fresh/runs/t2_6.json
93427c717f48820def5b7b8eabcd62d99a5e3911a47b6bb3f8bff697abdf73f7  results/fig4fresh/runs/t2_7.json
378e4a4ab5e9d4396ff09888125d80fe47c55c4b6386e6688358a2520628ed40  results/fig4fresh/runs/t2_8.json
63980169ba930e9418bb71f6431c13dda1543056c0556d5a8112c48af25b516f  results/fig4fresh/runs/t2_9.json
94346062afc7c08607780940985ad190436882e551433973a7bc6c60320c40d2  results/fig4fresh/runs/t3_0.json
dd1a9720bb4571b1e7ed2586abc23d76fbc19374602e30e0328726525f228a62  results/fig4fresh/runs/t3_1.json
34a663b4c1b54abaad3f76a1edd4ba45aaed3c93644c10e4e321eeb88376f5ea  results/fig4fresh/runs/t3_2.json
ebacf0b40067b5c890ee018613080e89e425b9c8488fc7cc325d83942177d367  results/fig4fresh/runs/t3_3.json
c2125cc5ceb113c742d7c253a5214a83c6112bbbbf785520c4753ea4269727cf  results/fig4fresh/runs/t3_4.json
67c2f4f8e50b252a4b1e1cf26c81794890091b9a884b166854e92f40cee11c5a  results/fig4fresh/runs/t3_5.json
2b27dfd941860681b73279d0a5d00fdd340f101ace448bee4ba3728af0462990  results/fig4fresh/runs/t3_6.json
01a35fa95cd103ee7770e23a5eafc56ba545ed42b855dc2876984b40c92e0b62  results/fig4fresh/runs/t3_7.json
afec054595a96fb89bc2367f0b8af4472bea2453cf057855c3d5316a2071e4c7  results/fig4fresh/runs/t3_8.json
5a086a3c2917f357c1f8f0f34427ff544faec8f2d43dccc77f88e44c229cd45e  results/fig4fresh/runs/t3_9.json
```
