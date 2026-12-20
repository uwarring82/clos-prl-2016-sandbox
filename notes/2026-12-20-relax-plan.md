# Do spin fluctuations keep falling after period 13?

20 December 2026 · Prospective ED protocol for human review · [Starting revision](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/4ad82dd3f486) · [Preparation results](2026-12-20-prep-results.md) · [Five-ion amendment](2026-12-20-prep-amend.md)

**Primary question.** At four ions, are spin fluctuations still elevated over periods 9–13, and do they fall towards the stationary four-period scale by periods 21–25? Test persistence separately through period 49. Use one to three ions as comparisons. The new grid has no scored outcomes at this freeze.

## What was already known

The maintainer proposed this test after inspecting selected traces. The [pilot replay](../experiments/relax/pilot.py) uses only periods 1–13 and existing spectral summaries. The table uses original thermal weights, the same support for each row and each trace’s native cadence. Rates are intervals per bare drive period. Spin SD uses both endpoints and the sample divisor.

| Ions | Method and detuning | Rate | SD 1–5 | SD 9–13 | SD at infinity | Q(12)/Q(∞) |
|---|---|---:|---:|---:|---:|---:|
| 2 | ED, +53 kHz | 40 | 0.19824 | 0.18177 | 0.19141 | 1.00570 |
| 3 | ED, +63 kHz | 40 | 0.16776 | 0.09322 | 0.08206 | 1.00648 |
| 4 | ED, resonance, cutoff 6 | 20 | 0.16370 | 0.09840 | 0.04481 | 1.00309 |
| 4 | MPS, resonance, cap 96 | 10 | 0.16762 | 0.10040 | — | — |
| 5 | MPS, resonance, cap 96 | 10 | 0.14581 | 0.10858 | — | — |

The MPS rows show the first archived pair. The [record](../results/relax/pilot.json) includes the second pair, box-normalised values and nested ED cadences. At four ions, normalising the cutoff-6 ED row gives 0.16794, 0.10095 and 0.04597. Its late SD is 2.20 times its **own** long-time SD. The larger MPS box needs its own reference. The five-ion model range 0.016–0.027 is conditional and cannot establish an equilibrium value.

Three ED settings show small purity excess at 12 periods alongside different spin behaviour. The previously quoted gains 2.73 and 2.81 are geometric centres across training settings. The ratios in the table compare each system with itself. Earlier ED archives already include trajectories through period 25 at some detunings. The following grid is separate from those records and from the pilot.

## Fixed inputs and windows

Run all 20 combinations of N = 1, 2, 3, 4 and **+57, +257, +457, +657, +857 kHz**. These offsets sample the same absolute detuning range across counts, away from earlier settings. Keep the [Table III central values](../bench/methods/propagators.py), spin initially up, end ion, equal masses, coupling scale 0.54, projected displacement and [real ED convention](../experiments/fig4time/fig4_ed.py). Equal numbers of drive periods represent different physical times. Equal MHz offsets also differ in units of the drive. The controls compare these specific preparations and Hamiltonians.

| Ions | Drive, MHz | Low → high inclusive cutoff per mode | High dimension |
|---|---:|---:|---:|
| 1 | 0.73 | 20 → 30 | 62 |
| 2 | 0.95 | 16 → 22 | 1,058 |
| 3 | 1.28 | 11 → 12 | 4,394 |
| 4 | 1.37 | 5 → 6 | 4,802 |

Retain the original geometric probabilities. Use the high box for the primary test. Also evolve the low support embedded in the high Hamiltonian, called the bridge. Low → bridge changes the dynamics at fixed support. Bridge → high adds thermal support. The four-ion claim is conditional on the box. No new four-ion component-dimension sweep is required.

Save the raw thermal spin expectation from periods 1 through 49 inclusive at 40 intervals per period. Analyse the nested **20** grid first. Form twelve local windows [a,a+4] for a = 1,5,…,45, each with 81 samples and divisor 80. Shared endpoints and a common trajectory make windows dependent. Report all starts, including rebounds. Also report SD on [1,13], [13,25], [25,37] and [37,49].

## A reference with the same window and sampling

For each trace write $z(t)=\mu+2\operatorname{Re}\sum_{g>0} A_g\exp(2\pi i g t)$ with frequencies in cycles per drive period. Group adjacent energy levels at 10⁻¹⁰ MHz. Use their centroids for the gaps. Group adjacent positive gaps at the same tolerance, taking the arithmetic mean gap and **summing amplitudes before squaring**. Include all equal-energy terms in μ. The continuous infinite-time variance is $s_\infty^2=2\sum_g|A_g|^2$.

Local centring removes part of a slowly varying signal. For m samples at rate r define the stationary reference as the mean local sample variance over a continuously translated window in the infinite-time limit.

$$
V_* = \frac{2m}{m-1}\sum_{g>0}|A_g|^2
\left[1-\left|\frac{1}{m}\sum_{j=0}^{m-1}e^{2\pi i g j/r}\right|^2\right].
$$

Averaging the sum of squares eliminates distinct physical frequencies. Subtracting the squared local mean gives the filter in brackets. Wrap frequencies only inside this sampling filter. The square root of the mean variance is an RMS scale. It is not the mean of the local SDs. Record $R_a=s_a/\sqrt{V_*}$ and $s_a/s_\infty$ separately. Also report the mean offset and RMS about μ, since a quiet window can sit far from the dephased mean.

$$
\operatorname{RMS}_a^2=\frac{m-1}{m}s_a^2+(\bar z_a-\mu)^2 .
$$

## Decision before new dynamics

The [scorer](../experiments/relax/score.py) gives equal weight to all five detunings. For the primary four-ion high box, continued decline requires **all** of the following.

1. The geometric mean of R at start 9 is at least 1.20.
2. The geometric mean of the paired ratios s(21–25)/s(9–13) is at most 0.90.
3. At least four of five individual ratios are below one.
4. The mean absolute log R is smaller at start 21 than at start 9. This guards against a large undershoot counting as approach to the reference.

Otherwise report that the grid did not demonstrate continued decline under this rule. For the secondary **sustained** label, require the primary test plus the same conditions at start 45 and at least five qualifying starts among 21, 25, 29, 33, 37, 41 and 45, each compared with start 9. These are practical effect sizes on a deterministic grid. A pass cannot establish irreversible relaxation, exclude coherent beats or provide a sampling p-value.

Repeat the rule at each other count and in the low and bridge boxes. In the high box check the 40 grid and group tolerances 10⁻¹¹ and 10⁻⁹ MHz separately. Display every result and flag any change of the four-ion primary decision as sensitivity. No secondary case can replace the primary. Keep every detuning. Retry technical failures at identical physics and disclose changes. An incomplete grid or undefined contrast has no verdict.

## Two secondary questions

- **Does the early transient flatten the across-count trend?** At each shared detuning fit log SD against log B with an intercept over N = 2, 3, 4, using the negative slope and $B=1/\mathrm{Tr}[\rho(0)^2]$ on the actual raw support. Show all four-period and 12-period slopes beside the infinite-time value. Compare [1,13] with [13,25] and [37,49]. A later steepening would be consistent with the proposed mechanism. Three counts cannot identify a causal preparation effect.
- **Has the mixed purity approached its limit?** Compute the continuous spectral purity Q(T) of the time-averaged state at T = 4, 12, 24, 48 and infinity, with the [triangular return identity](2026-12-20-fig4-return-plan.md). Report $G_T=\mathrm{Tr}[\rho(0)^2]/Q(T)$ and the number per count within 1% in Q(12)/Q(∞) of unity. Compare the same settings with their R curves. A common shift of the interval unitarily conjugates the averaged state. Its purity therefore cannot vary with the start of a fixed-length window. Small purity excess alone does not establish spin equilibration or monotone convergence.

## Execution and next benchmark

Before running the [driver](../experiments/relax/run.py), verify the DFN receipt. The driver also verifies it before each setting. Run sequentially or use one BLAS thread per worker. Use an empty output directory. Review the saved data, score and verification results before interpretation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/relax
python -I tools/verify_notes.py 2026-12-20-relax-plan
python -I "$p/pilot.py"
python -I "$p/test_relax.py"
python -I "$p/moments.py"
# Future study, after review
out=$(mktemp -d)
for n in 1 2 3 4; do
  for d in 57 257 457 657 857; do
    python -I "$p/run.py" "$out" "$n" "$d"
  done
done
python -I "$p/score.py" "$out" > "$out/score.json"
```

The [joint benchmark design](../experiments/relax/coverage.md) prioritises interval coverage at 16 draws, full-support ED, the four-ion cutoff-8 reference, and spin fluctuations from the same random vectors. It sets out the later five-ion extension through at least period 25. Its sampling implementation and acceptance rules require their own freeze before execution.

## Bound files

```sha256
a3345ea27d5889237116b402f78d4ff49d02d88180320b904a6f79bcfb03b979  experiments/relax/moments.py
c84e732eae611a688aace6cbad7622c758f1b2e7ea4ff35ac806b642ee8917f4  experiments/relax/pilot.py
17b30536ea0e058c10bfc19eb71b188e59d829a41947ec5c1519d7c5ea64a664  experiments/relax/reference.py
3b4f39d56efe5414665cf9568507c74acc4f7393240d31ce46184815ffddcaea  experiments/relax/run.py
f2dc7430d7e9f91d2cf3d450f40cd5862e54edf47d623e5aa092dc5c835a0a35  experiments/relax/score.py
307097a0cb2995be52febae7724a14e2ac8e37a7864abc69ff2285e22fdb8ae0  experiments/relax/test_relax.py
b83e224cd0c2763220209bfcb0ae50496aa473e1856032abb0044557eb5b1ff6  experiments/relax/coverage.md
18ddb9bb648c94faf9ccd384f6dc16ccd13ea36c40723ed8093f12c60ef6a590  results/relax/pilot.json
1d7fbe4827d22fa9e3e9d43409961bf0e104794523982e9e318b6dc94672bbf3  experiments/fig4fresh/compute.py
230aa9d0553da225a5d0029614e3bf2d6dab7d3b6cffda0c560346b9ffb6c4c6  experiments/fig4time/fig4_ed.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
d5dccd58e1040fd503228619ea579366d5726e7907642d8aa2b76dd2d495f712  results/fig4fresh/runs/t2_0.json
94346062afc7c08607780940985ad190436882e551433973a7bc6c60320c40d2  results/fig4fresh/runs/t3_0.json
f4956682c536acd741d1034065318ddf97a198dcb681961dd04c44143fd7d058  results/fig4time/runs/n4_det0.00_nc6.json
3d877597ebad606678b648ae7f7005638e9dd9793c1e1bed3e84160edbc76083  bench/methods/results/n4.json
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
b7c6372580c2e161be9059de1646bb8b3e48c2996775abe40d889bf199095b60  bench/methods/results/mps/n4_96_2.json
a14791a0ffd885bb6827f8f09a2d1ef372ba97eab13c9e6fbd2ef3752baab357  bench/methods/results/mps/n5_96_2.json
f7e7dee632132507c47036af68a350d4e1531ab2881e5c38c7daf42d6926a0cb  bench/methods/results/mps/phase-audit/n4_96_2.json
6a162821f614f7fb21b081afc8f6a4187ea888dad1c3064a25fd3b9e0d326cdd  bench/methods/results/mps/phase-audit/n5_96_2.json
```
