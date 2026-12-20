# Four-ion return probabilities · Cutoff protocol

20 December 2026 · OpenAI Codex for human review · [Starting revision](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/cef230dad9da) · [Earlier finite-window results](2026-12-20-fig4-time.md)

## Question and scope

Do either the component or whole-state effective dimensions stabilise when we enlarge the oscillator box at four ions? At 5→6 all nine detunings failed the 0.5% test for both definitions at every duration. The [previous score](../results/fig4time/score.json) binds the 18 archived baselines by SHA-256. Before testing any larger box, commit this plan and the analysis code, obtain a DFN receipt and verify it offline. Each run must verify that receipt and input manifest again.

Use all detunings 0.00, 0.20, 0.50, 0.70, 0.80, 1.00, 1.20, 1.40 and 1.60 MHz once per cutoff. Use the same spin-up preparation, end ion, equal masses, projected displacement and [Table III parameters](../bench/methods/propagators.py) as the [prior protocol](2026-12-20-fig4-time-plan.md). The bare drive is 1.37 MHz, axial frequency 0.708 MHz, coupling scale 0.54 and mode means (0.7, 1, 1, 1). Use ordinary product thermal probabilities renormalised in each box. The highest occupied index allowed in **each** mode is the inclusive cutoff.

| Cutoff | Hilbert dimension | Role |
|---:|---:|---|
| 5 | 2,592 | Archived baseline |
| 6 | 4,802 | Archived reference for the first new increment |
| 7 | 8,192 | New full diagonalisation |
| 8 | 13,122 | New full diagonalisation |

Both new boxes are mandatory regardless of the first comparison. Report missing runs as incomplete. Retry technical failures at identical physics and disclose any changes. No replacements, dropped settings, fitted slopes or extrapolations. This grid is smaller than the historical Fig. 4 cutoff of 12 in [Table II](https://arxiv.org/abs/1509.07712v2). It addresses the projected-exponential benchmark only.

## Two dimensions and four windows

Use the continuous observation interval $[1,1+T]$ in bare periods for $T=6,12,24$, and separately the infinite-time limit. Twelve periods is the focal finite comparison. Lag starts at zero because unitary evolution preserves overlaps under a common time translation. For either a pure initial Fock component or the thermal mixture $X$ define

$$
Q_X(T)=\frac{2}{T^2}\int_0^T(T-\tau)\,\mathrm{Tr}[X(0)X(\tau)]\,d\tau
=\sum_{ij}|X_{ij}(0)|^2\,\mathrm{sinc}^2(\pi(f_i-f_j)T).
$$

Frequencies are in cycles per bare period and sinc is $\sin(x)/x$. Evaluate the spectral sum in double precision without time quadrature. At infinity retain all equal-energy pairs, grouping adjacent eigenvalues at a separation of at most 10⁻¹⁰ MHz. Repeat at 10⁻¹¹ and 10⁻⁹ MHz and report the maximum relative sensitivity. Use the central tolerance for every decision.

- **Component dimension** $D_c=\sum_\alpha w_\alpha/Q_{\rho_\alpha}$. Integrate each pure return before taking the reciprocal and averaging.
- **Mixed dimension** $D_m=1/Q_{\sum_\alpha w_\alpha\rho_\alpha}$. Include transitions between distinct spin-up Fock states with both thermal weights.

Save diagnostic lag curves at 0 through 24 periods in steps of 0.1 for each new box. Report the maximum 7→8 absolute change in the mean pure return and in the unscaled mixed overlap. Their zero-lag values are one and the initial thermal purity respectively. These curves are separate from the continuous spectral estimator. Inverting the integrated **mean** pure return would change the component definition.

## Decision rule

For each detuning, duration and definition, report the signed increment $s=(D_b-D_a)/D_b$ for adjacent cutoffs $a,b$. An increment passes when $|s|\le0.005$. Label that cell stable on this grid only when **both** 6→7 and 7→8 pass. A definition at a given duration passes across the grid only when all nine settings are stable. Report pass counts and worst absolute changes including the historical 5→6 comparison, plus all individual values. Finite and infinite cases are judged separately. This diagnostic places no bound on residual truncation error.

## What drives a change?

For each new upper box also compute $D_*$ with the larger Hamiltonian and the old normalised thermal mixture embedded on its original four-dimensional Fock support. For each adjacent pair split the signed increment exactly into

$$
s=(D_*-D_a)/D_b+(D_b-D_*)/D_b.
$$

The first term changes the dynamics at fixed preparation. The second changes the ensemble in the same Hamiltonian. This ordering fixes the attribution when the two changes interact. Report the two signed terms, including cancellation.

As a further diagnostic let $R$ be the retained ordinary thermal probability. The unnormalised projected mixed purity is $R^2/D_m$. If this purity stayed fixed, normalisation alone would give $s=1-(R_a/R_b)^2$. Report this reference and the fractional change $(R_a/R_b)^2 D_{m,b}/D_{m,a}-1$ in the unnormalised purity ratio (lower over higher). Neither diagnostic alters the threshold.

## Execution and controls

The [kernel](../experiments/fig4return/return_ed.py) reuses the [real Hamiltonian](../experiments/fig4time/fig4_ed.py). It computes blocked density matrices without sorting transition gaps. The [tests](../experiments/fig4return/test_return.py) compare direct propagation, state and lag quadrature in a small four-ion box, nontrivial support embedding, degenerate subspaces and the two-increment rule. Pre-freeze checks used only synthetic systems and four ions at cutoffs 1, 2 and 6. At cutoff 6, resonance and +1.20 MHz, the new native dimensions reproduced the archived values within 3.1 × 10⁻¹⁴ relative error. No above-six dynamics were tested.

Plan local and standard Linux CI execution with double-precision NumPy and SciPy. Record revision, input hashes, UTC start, versions, elapsed time and thread settings. The [driver](../experiments/fig4return/study.py) writes each result exclusively. Use a fresh directory for a numerical replay. The score command reads the committed records. The [offline verifier](../experiments/fig4return/verify_return.py) independently reconstructs thresholds and checks purity and return bounds.

```sh
python -I tools/verify_notes.py 2026-12-20-fig4-return-plan
python -I experiments/fig4return/test_return.py
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
out=$(mktemp -d)
for nc in 7 8; do
  for det in 0 .2 .5 .7 .8 1 1.2 1.4 1.6; do
    python -I experiments/fig4return/study.py run "$det" "$nc" "$out"
  done
done
python -I experiments/fig4return/study.py score
python -I experiments/fig4return/verify_return.py
```

## Input manifest

```sha256
92c43302e5509fa7dec5a232b8293cfba6883f6db65e36fa7f0360767f79855d  experiments/fig4return/return_ed.py
13ebad433d451f6e5051814e0cdeed48d974f6b36dc07a00b90bbacce8312221  experiments/fig4return/study.py
90eaca743da88dc9d3c813cd2ece38618fd452a047c20c1d017a44042edf17da  experiments/fig4return/test_return.py
1f289d4222a5b60c3127a44f7b7970fc12d824be83f361fc38c2d938d7392fad  experiments/fig4return/verify_return.py
230aa9d0553da225a5d0029614e3bf2d6dab7d3b6cffda0c560346b9ffb6c4c6  experiments/fig4time/fig4_ed.py
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
51fc5e007fc46cf9b174135d17043cabd8820844571840f612e8621ade3cddd8  results/fig4time/score.json
807d24dd9c9c4e11582c432d617e76e3071e29373bd8fdcad5d07a332321e1c4  results/fig4time/runs/n4_det0.00_nc5.json
f4956682c536acd741d1034065318ddf97a198dcb681961dd04c44143fd7d058  results/fig4time/runs/n4_det0.00_nc6.json
5b7a68dc88bfbb6df55ce9daf3c2756ad389cef2af27900c08f4eb98de10d6b7  results/fig4time/runs/n4_det0.20_nc5.json
0bcfc5a601033b49251a211847a68797559070cbb8453a6dcbde0f9b7a832e3e  results/fig4time/runs/n4_det0.20_nc6.json
05a64b46740647b630bf5f03e5ff8a22730d31bce297af98e5fa90d49dded348  results/fig4time/runs/n4_det0.50_nc5.json
33d4c9e821eba2511cefcff8d6977dfd8f29c3cdbb6df617416546483eed24e7  results/fig4time/runs/n4_det0.50_nc6.json
6561d1467bea6ce05e4b886704b67baa5284626a23706c6be26011f943550016  results/fig4time/runs/n4_det0.70_nc5.json
b3a1fe8a48b355f4b2d5814e64afe1f54de769f6fa00ff66742ec519eaf5ef14  results/fig4time/runs/n4_det0.70_nc6.json
ff356aabdf0cff9b43891f64832334b8f2876ac2b4402d565423e0f4bc083256  results/fig4time/runs/n4_det0.80_nc5.json
cd3bf544b4e0ad5a8be2f24efd54284d5221a3c9194e98d25027cfe7e41cd045  results/fig4time/runs/n4_det0.80_nc6.json
ea58d3e7a26b726b741bf7b5313cb846809f44c78946f35ba5a2b716a54448d3  results/fig4time/runs/n4_det1.00_nc5.json
402bdd11ac0164d76b63227bdaf557df2258fff893a76217b05c030af7b6b805  results/fig4time/runs/n4_det1.00_nc6.json
32b4517492d1413813b0bdcb01d17b0aa242fd0c81e33535a9705d80edb4e88a  results/fig4time/runs/n4_det1.20_nc5.json
a2fe6ba8d84152e7342ce1a765298ebd16c935bfe996be67f3120b7296c3c9fe  results/fig4time/runs/n4_det1.20_nc6.json
27995b9cb6a2e40ede31197ddde0b59442f775aa238180c8a912f72f2f96a71e  results/fig4time/runs/n4_det1.40_nc5.json
489528ca693e9dd2b557a0d0621714ecac106475a0494a0703e1bd8084b7da7f  results/fig4time/runs/n4_det1.40_nc6.json
d692a9774da76bdeccec2f2ae62f9c6fe491d6f6a599270b70e4a3ed61cd514e  results/fig4time/runs/n4_det1.60_nc5.json
370143adb14e39db85b853e9e94709430da6e0fe9ba393dca2bae2312187847f  results/fig4time/runs/n4_det1.60_nc6.json
```
