# Which calculation reproduces the one-ion Fig. 2 archive?

**Lab note · 18 December 2026 · [Issue #1](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1)**

A finite oscillator with levels 0 through 10 reproduces all 201 stored numerical
values to roundoff. Both the [filename](../numerics/params/ref/1ion_wz0_num_nc20.dat)
and [supplemental Table II](https://arxiv.org/pdf/1509.07712#page=10) indicate
a cutoff of 20. The identity of the run used for publication remains open.

## Record and scope

| Field | Value |
|---|---|
| Source | [Clos et al., Phys. Rev. Lett. 117, 170401 (2016)](https://doi.org/10.1103/PhysRevLett.117.170401), Fig. 2(a) |
| Code revision | `c42f4f2d834f8215e0fbdb331d3c886cbe209c96` |
| Run | [JSON record](../results/fig2_archive/2026-12-18.json), 11:19:51 UTC, 0.071 s including provenance capture |
| Result SHA-256 | `3d0b17456fe65f1a5963fff827ad4132fb372d06db716987f0c880c8a8d121f0` |
| Environment | Linux x86_64, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, single BLAS thread requested |
| Contribution | OpenAI Codex, exploratory reconstruction and numerical checks for this project, awaiting human review |
| Reuse | [MIT for code](../LICENSE), [CC BY 4.0 for note and derived results](../LICENSE-text). See [provenance](../PROVENANCE.md) for the separate source data. |

This is a retrospective comparison to the group's numerical file. The experimental
populations were excluded. All samples were available during development.
No held-out prediction or uncertainty estimate follows from these residuals.

## How the candidate was identified

We first reproduced the [sandbox configuration](../numerics/params/fig2_N1_dense.json).
The archive spacing of 0.0735 suggested a 0.1 µs grid for a Rabi frequency
of 0.735 MHz. Exploratory least-squares comparisons of the same trace suggested
a mean occupation near 0.75 and a Lamb–Dicke parameter near 0.531. Varying
the Fock cutoff and how the displacement was constructed isolated the finite
11-level case. We then checked the constants against the archived dynamics
source. The [replay](../experiments/fig2_archive.py) fixes the candidate before
evaluation and contains no optimizer.

- **Calibration.** [Table III](https://arxiv.org/pdf/1509.07712#page=12) gives
  axial frequency 0.724(2) MHz, Rabi frequency 0.73(1) MHz and mean occupation
  0.8(1). We fix the axial frequency at 0.724 MHz. We infer 0.735 MHz and 0.75
  for this file. The normalized time grid by itself cannot fix an absolute
  frequency scale.
- **Legacy convention.** The [January 2015 dynamics source](https://github.com/uwarring82/iontrap-dynamics/blob/b7f1d7bea783d98119781ff2966b3939f9958346/legacy/clos%202016%20prl/sbevol_2015_01.m#L47-L66)
  exponentiates in the finite oscillator. Its lines 56 and 188–199 give
  $\lambda=279.65\,\mathrm{nm}/\sqrt{2}$, $m=25\times1.66\times10^{-27}\,\mathrm{kg}$
  and $\hbar=1.05457173\times10^{-34}\,\mathrm{J\,s}$. Keeping that rounding gives
  $\eta=(2\pi/\lambda)\sqrt{\hbar/(2m\omega_1)}=0.531030959547895$.
  The source describes an algorithm. It does not record this particular invocation.
- **Time and sign.** Interpret column one as $x=t/\tau_S$ with $\tau_S=2\pi/\Omega$.
  Evaluate at the original 201 points from 0 to 14.7, with $t$ in µs given by
  $x/(\Omega/2\pi)$ for frequencies in MHz. The candidate runs to 20 µs.
  At zero detuning the initial spin has $\sigma_z=+1$ in the code, consistent
  with the first numerical value. This check leaves the experimental ket naming
  and the convention at nonzero detuning open.

## Two controls matter

For one mode we use the spin-flip block $\Omega D/2$ in $H/\hbar$, with
$D=\exp[i\eta(a+a^\dagger)]$. The pinned solver builds the exponential with
30 extra Fock levels and projects it back. The finite construction truncates
$a$ first. Both use a normalized geometric thermal mixture on $0,\ldots,n_c$.
At mean occupation 0.75 the retained mass before normalization is
$1-(3/7)^{n_c+1}$. It rounds to 1.00 at both cutoffs, so the two-decimal
population in Table II cannot distinguish them.

For each row, subtract column two from the predicted spin expectation at
each stored time. RMS is the square root of the unweighted mean squared
difference. Both error columns are dimensionless.

| Settings | Cutoff | Displacement | RMS | Maximum absolute error |
|---|---:|---|---:|---:|
| Sandbox baseline | 20 | Projected | 0.0946596 | 0.256000 |
| Candidate | 20 | Projected | 0.000499452 | 0.00110337 |
| Candidate | 20 | Finite | 0.000499429 | 0.00110331 |
| Candidate | 10 | Projected | 0.000544000 | 0.00145876 |
| Candidate | 10 | Finite | 3.90 × 10⁻¹⁴ | 1.14 × 10⁻¹³ |

At fixed candidate parameters, changing either the cutoff or the boundary
construction alone leaves a visible numerical residual. The final row matches
the archive. Direct matrix exponentiation and a density-matrix trace on the
same Hamiltonian give RMS 3.47 × 10⁻¹⁴. This checks propagation and readout.
It cannot validate the historical parameter choices or establish convergence
to the infinite oscillator.

## Reproduce and follow up

From the repository root with NumPy and SciPy installed, run

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -I experiments/fig2_archive.py
(cd numerics && python -m pytest -q)
```

The program emits JSON on stdout and checks both matching curves pointwise
with absolute tolerance 10⁻¹⁰ and zero relative tolerance. The record includes
the SHA-256 hashes of the scripts, parameters and numerical trace with LF
line endings. Compare numerical values within tolerance. Runtime, commit,
environment and creation time can change on replay.

Retain both the original baseline and the archive label. Look for an original
driver, run log or figure assembly record linking this particular table to
the published curve. Record further evidence in a new dated note.
