# Which spectral terms change the ordering of spin fluctuations?

18 December 2026 · [Prior paired study](2026-12-18-paired.md) ·
[Settings](../experiments/protocols/spectral.json) · Base `da33264`

**Known before this analysis.** In the noiseless one-ion calculation,
989 of 3,061 integer starts reverse the long SD ordering at 12 bare
Rabi periods. At 48 periods only starts 520, 699 and 1,486 do so.
We have yet to rank spectral terms. We will test how averaging changes
the spread across window positions and identify the responsible terms.
This is a prospective decomposition of previously explored traces.

## Model and estimator

Use the unchanged projected exponential Hamiltonian, spin up, normalized
thermal weights and parameters in the [window protocol](2026-12-18-windows-plan.md).
Compare +0.70 MHz minus zero. Let x be the start in bare Rabi periods,
L the length, r the samples per period and N = rL. Sample x + k/r for
k = 0,…,N−1. Use a separate window mean and the sample variance divisor
N−1. Compute the variance of the thermal expectation of spin z. Average
the signal over the initial mixture before taking its variance.

In ascending energy order use each transition i < j once. Write
$f_a=(E_j-E_i)/\Omega$ in cycles per period using ordinary frequencies
in MHz, $c_a=\rho_{ij} Z_{ji}$ in the energy basis and
$z(t)=z_{dc}+2\operatorname{Re}\sum_a c_a e^{2\pi i f_a t}$.
The diagonal offset cancels on centering. Keep equal and close gaps
as separate transitions with their complex coefficients. Equal gaps
add coherently, including in the covariance. Flag retained gaps
within $10^{-12}$ of each other and avoid assigning such a pair
a unique physical interpretation. Do not merge within a Fourier bin.
Sort by decreasing coefficient magnitude, then frequency and indices.
Omit only a trailing set with $2\sum |c_a|\le 10^{-10}$. Record the
bound and retained count at each detuning.

## Finite sums and attribution

Let $K(f)=N^{-1}\sum_{k=0}^{N-1}\exp(2\pi i f k/r)$. Use the analytic
geometric sum with its removable limits at multiples of r. Wrap only
the sampled kernel argument. In physical labels keep the original
frequencies. Set $A_a=c_a\exp(2\pi i f_a x)$. For each pair $a\le b$,
multiply the following two real parts by $2(2-\delta_{ab})N/(N-1)$.

$$
\operatorname{Re}\{A_a A_b^*[K(f_a-f_b)-K(f_a)K(f_b)^*]\},
\qquad
\operatorname{Re}\{A_a A_b[K(f_a+f_b)-K(f_a)K(f_b)]\}.
$$

Group the difference terms into the constant diagonal D and the
off-diagonal beats B. Group all sums including self harmonics in S.
Subtract the zero-detuning groups from those at +0.70 MHz, so the
contrast V = D + B + S is a difference of sample variances. Convert
V to the SD contrast by dividing by the sum of the two SDs. Keep
the closed ±0.001 near-tie band in SD units throughout.

1. For 48-period starts 1 through 3,025 compare 12-period windows
   starting 18 periods later, sharing the same sample center. Also
   compare starts without shifting. Report counts and the population
   SD across positions of V, B and S. Partition the spread of V using
   cov(B,V)/var(V) and cov(S,V)/var(V). These signed shares include
   correlations and may lie outside [0,1]. Report the separate spread
   of B for each detuning.
2. Within each length, rank oscillatory terms across both detunings by
   absolute sinusoidal amplitude including the mean subtraction,
   multiplicity and sample correction. Exclude D. Break ties by
   detuning, difference before sum, then sorted line positions.
   Keep the top five at each length. Report their transition indices
   (zero based), frequencies, amplitudes at both lengths and signed
   covariance shares in V at the matched centers. Follow the leading
   12-period term and the leading five together at both lengths.
   Subtract their signed contributions algebraically, record residual
   spread and count crossings of the original SD band times the
   original SD sum. This diagnostic keeps the threshold fixed.
   It does not simulate removal of physical transitions.
3. Save D, B, S and the leading terms at start 1 and at all three
   known 48-period exceptions, at both lengths. Repeat the analysis
   at cutoff 30 and rate 128, and cutoff 40 and rate 64, in addition
   to the primary cutoff 30 and rate 64. Report any leading changes.
   Each setting uses its own spectra and rankings.

## Validation before interpretation

Reconstruct both SDs and their difference at every integer start
for L = 12 and 48 plus the 3,072-period reference at start 1.
Check against direct sample SDs from the separate real-basis
propagation at all three settings. Require maximum absolute errors
below $10^{-8}$ and identical three-way classifications. Verify the
prior primary counts and exceptions. Report discrepancies before
interpreting the decomposition. Include synthetic tests for DC,
complex phases, repeated gaps, sampling aliases and centering.
Overlapping windows are dependent. The sampled reference is finite.
No inference about five ions or the original 82 versus 92 measurements
is planned.

OpenAI Codex prepared this plan for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text and derived records are CC BY 4.0.

```sha256
7b8b203e92dfa4c5ee921a5c7ca67665ee9f381ba8ed5a5fd6526ab164bb9926  experiments/protocols/spectral.json
25bcc7ba319e53886c53d76325d2413d0d39a7d2fda004b8e132362b16df0753  experiments/protocols/windows.json
e00655d1f760fdae4719953b7450dc8340aed7652ec6368300f9a4b32e6681e7  experiments/protocols/paired.json
b7bde26e993d82a5bd37f22eaa58553621f4b156579e1372f9a7b97ddac1bbdf  experiments/windows.py
b3c865b828babe910829f4e40663965fd329f51da7aa49b9c7d8a96c7fa6ba75  experiments/windows_check.py
86f9d2dc43e5b29b5ec62a0f85c8fde478d06362070256c08f5506695837a78e  experiments/paired.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
5876b66ab33289845a833dabec32e91b164f9947fc6a72398c5ca42f1c1fed64  results/paired/run.json
ae3484968ea2a93de7fce9201c3a776ba81956f751d897bf2b4ac8192298819a  results/paired/followup.json
6c627c958d8701b8f7c689aa36bc1f39f9ca47c17a162aee271d608b5af57976  notes/2026-12-18-paired.md
a3bad8dd8e8ca7bb13e88fe836b2e9d21ea10fd891409aed45b633e0b7745b20  notes/2026-12-18-windows-plan.md
366f468545412539a539368fb7f28b368110ef7e2d77fe6354e1eb2cecad8969  notes/2026-12-18-paired-plan.md
```
