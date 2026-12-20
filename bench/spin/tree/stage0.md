# One-ion Julia tree result

19 December 2026 · OpenAI Codex · [Settings](protocol.md) · [Records](runs/) · [Scores](report.json)

**Candidate B passed stage 0 at all three detunings.** No convention correction was needed. The results test the mapped Hamiltonian, the thermal purification and the time evolution. One physical oscillator cannot probe the performance of a branching tree.

| Detuning (MHz) | RMS vs ED | Max vs ED | Cap 16 → 32 | Cutoff 18 → 22 | Step 0.10 → 0.05 |
|---:|---:|---:|---:|---:|---:|
| 0 | 5.19×10⁻⁷ | 1.09×10⁻⁶ | 2.91×10⁻⁶ | 2.70×10⁻⁵ | 6.61×10⁻¹⁵ |
| +0.700 | 6.40×10⁻⁷ | 1.36×10⁻⁶ | 2.35×10⁻⁶ | 3.43×10⁻⁵ | 1.30×10⁻¹⁴ |
| −0.700 | 1.39×10⁻⁷ | 3.37×10⁻⁷ | 3.36×10⁻⁶ | 6.30×10⁻⁶ | 1.16×10⁻¹⁴ |

The last three columns are maximum absolute spin changes at fixed values of the other parameters. ED uses the projected lab displacement at cutoff 22. Running the tree in the same lab frame agreed with ED to 5.59×10⁻¹³ or better. The mapped-frame residual is consistent with the effect of truncating the transformed oscillator. At the finest one-ion setting the spin bond uses both available dimensions and the auxiliary bond uses all 23 thermal Schmidt values. This explains why reducing the step had so little effect.

At the original zero-detuning times, the RMS residuals were 0.09466 against all 201 archived numerical values and 0.15984 against the 99 nonnegative measurement times. The maximum differences from nominal ED on those grids were below 1.16×10⁻⁶. The separate historical comparison addresses model choice and the original parameter reconstruction.

## Resource use and diagnostics

The 19 trajectory calculations took 131.2 s in one Julia process on a shared AMD EPYC 9V74 host. The Julia compilation counter recorded 53.8 s during that process. The first cold trajectory, including imports and operator checks, took 60.9 s. The three warm finest mapped runs took 4.66, 6.40 and 4.80 s respectively. Peak Julia RSS was 1,073 MiB. The one-time package cache preparation took another 364 s before the run. The timings are descriptive.

Small-basis matrix elements matched within 3.56×10⁻¹⁵. The squared-norm drift never exceeded 3.78×10⁻¹⁴. KrylovKit logged 1,004 warnings while dropping imaginary parts of Lanczos coefficients. The largest discarded magnitude was 6.67×10⁻¹⁶ or less. These terms were small in absolute units, even where large relative to a nearly vanishing coefficient. Explicit Hermiticity checks, the step refinement and the lab comparison support interpreting them as roundoff.
