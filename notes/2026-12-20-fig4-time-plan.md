# Does a finite window change the Fig. 4(b) slope?

20 December 2026 · Dense ED protocol · OpenAI Codex for human review · Baseline [v0.1.0](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/099835436740)

This is a prospective calculation on previously studied parameters. The [artwork fit](2026-12-18-review.md), [one-ion window results](2026-12-18-windows.md) and [zero-detuning solver checks](../bench/methods/CAP96.md) informed the design. Before running this grid, freeze the protocol, inputs and scoring code publicly. The primary contrast is the change in the within-ion exponent when a finite spin SD replaces its infinite-time limit, holding the abscissa fixed. A secondary prediction test asks whether the observation duration carries useful information in the abscissa itself. Neither test fits new experimental data.

## Settings and cutoffs

Use each distinct pair of ion count and detuning in the [review record](../results/review/fig4.json) field `fit_rows` once. Ignore symbol multiplicity, recorded dimensions and measured ordinates. Fit tier 1 alone, then report tier 2 as a separate sensitivity analysis including all of tier 1. Include every setting regardless of diagnostic outcome. Stop scoring an incomplete tier if any required record is missing, invalid or singular.

| Tier | Ions | Distinct settings | Lower → higher cutoff per mode | Higher dimension |
|---|---:|---:|---:|---:|
| 1 | 1 | 11 | 20 → 30 | 62 |
| 1 | 2 | 12 | 16 → 22 | 1,058 |
| 1 | 3 | 4 | 11 → 12 | 4,394 |
| 2 addition | 4 | 9 | 5 → 6 | 4,802 |

Four ions supply 63.97% of the within-count log-dimension sum of squares in the restricted, symbol-weighted artwork fit. This motivates tier 2 but does not predict leverage on this grid. [Clos et al., supplement, Table II](https://arxiv.org/abs/1509.07712v2) gives four-ion dynamics cutoffs 5 and 6 for Figs. 3(b) and 2. Fig. 4 used a block calculation with cutoffs 20, 20, 20, 12 and 7 for one through five ions. The present boxes test a mechanism. They cannot reconstruct the historical curve. All seven high-dimension symbols above 25 are five-ion points outside these tiers.

Use the [benchmark Hamiltonian](../bench/methods/propagators.py), equal masses, end spin, Lamb–Dicke scale 0.54, nominal Table III mode temperatures, axial frequency and drive, and the projected exponential in the real Fock gauge. Retain levels 0 through the tabulated cutoff inclusive. Start at time zero with spin up and all product thermal probabilities renormalised in the box. Report the ordinary retained probability separately from the [inferred square-root population coordinate](2026-12-18-population.md). The historical polynomial and extrapolation are outside this calculation.

## One window for both axes

Use bare Rabi periods. For lengths $T=6,12,24$ observe the interval $[1,1+T]$. The primary 12-period window thus spans periods 1–13. Compute sample SD of the thermal expectation of $\sigma_z$ with divisor $m-1$, endpoints included, 20 intervals per period (121, 241, 481 samples). Repeat with 10 intervals per period on the nested grid. The infinite-time ordinate is continuous population RMS about the dephased mean. For each distinct positive gap sum the transition amplitudes before squaring their modulus, then double the sum of squares and take its square root. Exclude zero gaps.

For the abscissae, form a **continuous** time average over the same interval. Let $X$ stand for a pure spin-up Fock component $\rho_\alpha$ or the thermal mixture $\rho=\sum_\alpha w_\alpha\rho_\alpha$. Unitary time translation makes the overlap of two evolved states depend only on their lag. Integrating over the square of observation times gives

$$
Q_X(T)=\mathrm{Tr}(\overline X_T^2)
=\frac{2}{T^2}\int_0^T(T-\tau)\,\mathrm{Tr}[X(0)X(\tau)]\,d\tau
=\sum_{ij}|X_{ij}(0)|^2\,\mathrm{sinc}^2(\pi(f_i-f_j)T).
$$

Here $f_i$ are energy frequencies in cycles per bare period and $\mathrm{sinc}(x)=\sin(x)/x$. Zero is a lag, regardless of the observation start. ED evaluates the final expression without time quadrature. Prespecify both

$$
D_{\rm comp}(T)=\sum_\alpha w_\alpha/Q_{\rho_\alpha}(T),\qquad
D_{\rm mix}(T)=1/Q_\rho(T).
$$

The first follows the repository’s component convention. The second includes cross-component overlaps. In the exact limit keep all equal-energy pairs, including degenerate subspaces. Every remaining kernel term is non-negative. Each finite dimension is therefore bounded above by **its own** infinite-time value for the same model, box and weights. Monotonicity and a bound against a differently truncated historical calculation do not follow.

Group adjacent sorted energies within $10^{-10}$ MHz, replace each group by its centroid for the gap calculation and group adjacent sorted positive gaps at the same tolerance. Repeat all infinite-time quantities at $10^{-11}$ and $10^{-9}$ MHz. Report maximum relative shifts as diagnostics. Finite windows use ungrouped eigenvalues.

### Relation to equilibration bounds

[Short and Farrelly, New J. Phys. 14, 013063 (2012)](https://doi.org/10.1088/1367-2630/14/1/013063), [Theorem 1 and Eqs. (1)–(4)](https://arxiv.org/abs/1110.5759), bound the finite-time mean-square departure from the **infinite-time** expectation. With ℏ = 1 their bound is $N(\epsilon)\|A\|^2[1+8\log_2(d_E)/(\epsilon T)]/d_{\rm eff}$, where $N(\epsilon)$ counts the largest number of ordered distinct-level gaps in an interval of width $\epsilon$, and $d_E$ counts distinct energies. They use $d_{\rm eff}^{-1}=\sum_E[\mathrm{Tr}(P_E\rho)]^2$. For mixed states with degenerate levels this can differ from the dephased state's purity. Our finite-window sample SD subtracts its own sample mean. We make no novelty claim and do not substitute a finite purity into their theorem.

## Fixed comparisons

1. **Numerical sensitivity.** For each setting and duration, including infinity, compare lower versus higher cutoff at the fine cadence. Compare both cadences at the higher cutoff for finite SD. Define relative change as the absolute difference divided by the finer value. Use ≤1% for SD (both checks) and a separate ≤0.5% for **each** dimension (cutoff only). These design tolerances do not bound the remaining error. Count settings missing each limit at any duration and list failed windows. Interpret affected fits as box- or cadence-sensitive, with no pruning or retuning.
2. **Primary estimate.** At higher cutoff and fine cadence fit $\log s=a_N-p\log D_{\rm comp}(\infty)$ by equal-setting least squares. Report $p_{12}-p_\infty$ with both slopes, no prescribed sign. Repeat with a shared intercept, then at lower cutoff or lower cadence separately. The primary tier has 27 settings. Report the 36-setting tier separately. The historical 0.208 uses different weights and data.
3. **Matched-window prediction.** For each dimension definition cross all three finite SD lengths with all three dimension lengths and with infinity. Hold out each setting in turn, refit on the remaining settings, and predict its natural log SD. Compare RMSE pooled over the three matched cells, the six off-diagonal placebo cells and the three infinite-dimension cells. Also predict from the mean log SD of other settings within the same ion count. Use equal weight per prediction within each comparison. Report every cell, both tiers, pooled-intercept fits and both numerical sensitivities. The matched predictor has an advantage only if its RMSE is strictly smaller than all three alternatives for that definition. Treat a reversal under refinement as unstable. Common spectral weights and nested windows can induce deterministic covariation. This control cannot identify causation or supply independent samples.

## Beyond this grid

A later five-ion benchmark should test return probabilities alongside spin traces. Drawing a component by its thermal weight and propagating once yields a sample of the component reciprocal purity if its lag integral is evaluated accurately. Averaging these reciprocals targets the component sum. Inverting a noisy purity estimate can introduce bias. The mixed definition needs cross terms. Validate integration, truncation and sampling against ED before choosing a primary five-ion coordinate.

## Replay

Use Python with NumPy and SciPy from the repository root. Each worker uses one BLAS thread. The [driver](../experiments/fig4time/fig4_study.py) hashes this note, model and selection inputs, saves the full fine trace and checks existing records before resuming. The [kernel](../experiments/fig4time/fig4_ed.py) is tested against direct quadrature, degeneracies and independent spin evolution.

```sh
python -I experiments/fig4time/test_fig4_ed.py
python -I experiments/fig4time/test_fig4_study.py
out=$(mktemp -d)
python -I experiments/fig4time/fig4_study.py run "$out" --ions 1 2 3 --jobs 3
python -I experiments/fig4time/fig4_study.py score "$out" --through 3
python -I experiments/fig4time/fig4_study.py run "$out" --ions 4 --jobs 3
python -I experiments/fig4time/fig4_study.py score "$out" --through 4
```

## Input manifest

```sha256
230aa9d0553da225a5d0029614e3bf2d6dab7d3b6cffda0c560346b9ffb6c4c6  experiments/fig4time/fig4_ed.py
23b1296e7a4eb66a1ca89b51daf290d9d2d7f71c7455a06faed52e099db6a187  experiments/fig4time/fig4_study.py
8c9f24bf131a779680d48fa1f770b9f90a400816bc0a0f2501c4a7616cc730ed  experiments/fig4time/test_fig4_ed.py
6a4f9430e93477d3104903aecc9525afc9055ceff74b12476e2b1353187a9e7a  experiments/fig4time/test_fig4_study.py
1abf92e6fdb80269adae29205e55b7117853edcae2e9862d074323124792ece0  results/review/fig4.json
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
```
