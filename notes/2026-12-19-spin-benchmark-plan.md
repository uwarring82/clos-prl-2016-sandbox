# Plan: alternative methods for the spin dynamics

19 December 2026 · Claude (Anthropic) · Draft for human review · No benchmark has been run

**Three methods are worth testing against the existing references before more time goes into the MPS: an influence-functional tensor network, a tree tensor network, and the non-interacting-blip approximation as a control.** All three target only ⟨σz⟩(t). The plan fixes references, convergence sweeps and pass criteria before any run, so that a failure counts.

## Why these methods apply: an exact map to a spin–boson form

With V = |↑⟩⟨↑| + |↓⟩⟨↓| ⊗ D, the spin flip σ₊D of the lab Hamiltonian becomes a bare σ₊. The up branch keeps its bath unchanged; the down branch sees displaced oscillators. In ordinary MHz:

```latex
H''/h = \frac{\Omega}{2}\sigma_x + \frac{\omega_z}{2}\sigma_z + \sum_j \omega_j a_j^\dagger a_j
      + |{\downarrow}\rangle\langle{\downarrow}| \otimes \sum_j \left[\omega_j \eta_j\, i(a_j^\dagger - a_j) + \omega_j \eta_j^2\right]
```

The initial state |↑⟩ ⊗ ρ_thermal is unchanged by V, so the bath starts in its own thermal state and couples linearly through the projector |↓⟩⟨↓|. The spin dynamics therefore depend on the modes only through the bath correlation function

```latex
C(t) = \sum_j (\omega_j \eta_j)^2 \left[(2\bar n_j + 1)\cos(2\pi\omega_j t) - i\,\sin(2\pi\omega_j t)\right]
```

and the static bias Σ_j ω_j η_j² on |↓⟩. [`bench/spin/mapping_check.py`](../bench/spin/mapping_check.py) confirms the map against the pinned dense solver: one ion at cutoff 60 agrees within 1.0×10⁻¹² at detunings 0 and ±0.5 MHz; two ions at cutoff 22 agree within 1.4×10⁻⁶, a truncation-level difference ([record](../bench/spin/results/mapping_check.json)). The sign of the coupling does not affect ⟨σz⟩.

With the end-ion amplitudes (Σ_j b_j² = 1) the bias is 0.21 MHz for every ion number. Adding ions does not strengthen the coupling; it spreads the same total over more, incommensurate frequencies.

| Ions | Couplings ω_j η_j (MHz) | Drive Ω (MHz) | Highest mode (MHz) | 13 periods (µs) |
|---:|---|---:|---:|---:|
| 1 | 0.391 | 0.73 | 0.72 | 17.8 |
| 2 | 0.270, 0.355 | 0.95 | 1.22 | 13.7 |
| 3 | 0.220, 0.355, 0.242 | 1.28 | 1.70 | 10.2 |
| 4 | 0.191, 0.339, 0.297, 0.142 | 1.37 | 2.16 | 9.5 |
| 5 | 0.171, 0.322, 0.320, 0.202, 0.077 | 1.58 | 2.60 | 8.2 |

Couplings and the drive are comparable to the mode frequencies, so no small parameter is available. The memory of C(t) does not decay: the modes are undamped and their recurrences are the revivals of Fig. 2(a).

## Fixed references

| Ions | Reference | Its uncertainty |
|---:|---|---|
| 1–2 | Dense ED, `numerics/clos_ed.py`, cutoff 22 | two ions: cutoff 16 → 22 changes ⟨σz⟩ by at most 3×10⁻⁵ |
| 3 | Dense ED at cutoff 14 (dimension 6,750) | cutoff 13 → 14 changes ⟨σz⟩ by up to 2×10⁻⁴ at 2.95, 3.00 and 6.5 periods |
| 4–5 | Purified MPS, cap 96 at 0.05 periods (to be run), with cap 64 at 0.05 | the last cap increment, currently 0.002–0.003 after 9 periods |
| 4–5 | Chebyshev typicality from PR #20 | pointwise standard errors 0.009–0.011, correlated in time |

Common settings: Table III central values, equal masses, end spin, spin up, η = 0.54 at the first mode, thermal weights from the stated mean occupations, 131 samples over 0–13 bare periods. Main runs at zero detuning; for one and two ions also ω_z = ±0.5 MHz, because the negative-detuning bug found on `study/purified-mps` shows that sign handling needs a test.

## Candidates

### A. Influence-functional tensor network (TEMPO and PT-TEMPO)

The bath enters only through C(t), so the cost does not depend on the number of modes or their temperature, only on the time step, memory length and compression. That attacks the MPS's weak points directly: hot modes and growing ion number. Implementation: [OQuPy](https://arxiv.org/abs/2406.16650), which takes a spectral density J(ω) = Σ_k |g_k|² δ(ω − ω_k) with coupling S ⊗ Σ_k (g_k b_k + g_k* b_k†), a time step, a memory cut-off and a relative singular-value threshold. Method papers: [TEMPO](https://doi.org/10.1038/s41467-018-05617-3) and [PT-TEMPO](https://doi.org/10.1103/PhysRevLett.123.240602).

- **Mapping:** S = |↓⟩⟨↓|, system Hamiltonian Ω/2 σx + ω_z/2 σz plus the bias on |↓⟩, and one line per mode with |g_j| = ω_j η_j in OQuPy's convention (the phase of g_j does not matter). OQuPy sets ħ = 1, so frequencies and couplings enter in angular units (2π × MHz with µs). Stage 0 confirms both on one ion.
- **Discrete lines:** if only J(ω) can be supplied, represent each line by a narrow Lorentzian of width γ and extrapolate γ → 0; damping biases the result roughly as γt, so γ must stay below about 10⁻³ of the line frequency over 13 periods. A custom correlation-function input, if available, avoids this.
- **Memory:** C(t) never decays, so the memory cut-off must cover the whole window: about 400–900 steps at 0.02 µs. The construction cost is linear in the number of memory steps; whether the bond dimension stays bounded is the open question.
- **Sweeps:** time step 0.04, 0.02, 0.01 µs; singular-value threshold 10⁻⁶, 10⁻⁷, 10⁻⁸; γ in three decades if needed.

### B. Tree tensor network (multilayer MCTDH)

A tree that matches the star geometry (spin at the root, each mode a leaf or small subtree) may need smaller bond dimensions than the chain used in the purified MPS. It also gives a cross-check by an independent code, and it keeps the wavefunction, so mode-resolved quantities remain available later. Candidates: [pyTTN](https://arxiv.org/abs/2503.15460) (Python, finite temperature, spin–boson examples) and [MPSDynamics.jl](https://arxiv.org/abs/2406.07052) (Julia, tree and chain states, finite temperature); [Renormalizer](https://arxiv.org/abs/2407.13098) as a fallback. Method background: Wang and Thoss, J. Chem. Phys. 119, 1289 (2003).

- **Frame:** the mapped form above, where every coupling is linear and local operators are tridiagonal, and the lab form as a control.
- **Thermal state:** the package's thermofield or purification route, kept identical in both frames.
- **Sweeps:** bond dimension per layer in three steps, two tree shapes, two time steps.

### C. Non-interacting-blip approximation (control)

The classic second-order expansion in the tunnelling term for exactly this spin–boson form ([Leggett et al. 1987](https://doi.org/10.1103/RevModPhys.59.1)). It costs seconds and needs only C(t) and the bias. With Ω comparable to the mode frequencies it is expected to fail; its role is to show that the benchmark separates approximate from exact methods. A pass would itself be a finding.

### Not included

HEOM gains nothing for undamped discrete modes, where it reduces to the Fock expansion already in use. Mean-field, cumulant and semiclassical methods are uncontrolled in this strong-coupling, revival regime. Neural-network states are not yet a reliable reference. More exact-vector refinements change the limit only by a constant factor.

## Stages and pass criteria

Fixed before any run. A difference is the largest absolute change of ⟨σz⟩ over the 131 samples; "self-converged" means the last refinement of every convergence parameter changes the trace by at most 0.001.

| Stage | Content | Pass |
|---|---|---|
| 0. Conventions | One ion, zero and ±0.5 MHz detuning, against dense ED | difference ≤ 0.003 and self-converged; otherwise fix conventions once, then stop the method |
| 1. Accuracy | Two and three ions against dense ED | difference ≤ 0.003, self-converged |
| 2. Four and five ions | Against the cap-96 MPS | difference ≤ max(0.003, last MPS cap increment); a larger difference triggers a check of both, not a verdict |
| 3. Cost and stress | Ions 1–8 (synthetic chains from `numerics/chain.py`, mean occupation 1) and five ions with all occupations doubled | record wall time, memory and self-convergence; no reference beyond five ions |

**A method advances** if it passes stages 0–2 and either costs at most the cap-64 MPS at five ions (about 30 minutes on one core) or shows cost growing at most linearly with ion number and polynomially with occupation in stage 3. **A method stops** if stage 0 fails after one convention fix, or stage 1 is not met within one working day of effort. Timings use one BLAS thread and report the host.

## Order of work

1. Stage 0 for C, then for A (half a day; A includes installing OQuPy and the γ question).
2. Stage 1 for A; install B and run its stage 0 (one day).
3. Stage 2 once the cap-96 MPS runs exist; stage 3 for whatever survives.

The cap-96 MPS runs (about 1.5 hours each) can proceed in parallel.

## Deliverables

Code and records under `bench/spin/<method>/`, one JSON per run with input SHA-256, parameters, timings and package versions; one note per method with its stage results, including failures. Earlier notes and records stay unchanged.

## Questions for review

1. Should stage 0 also compare with the archived 2015 one-ion trace and the measured one-ion data on `main`? They test the model, not the method, so the plan leaves them out.
2. Python (pyTTN) or Julia (MPSDynamics.jl) for B? Python keeps one toolchain; Julia's package also offers the chain-mapping method that may suit larger chains.
3. Is ±0.5 MHz the right detuning for the sign test, or should it follow a detuning from the paper?

The SHA-256 manifest covers the files this plan relies on.

```sha256
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
14eb5fb39e609082d7242944d4995e974226ee648e580d7aa5ec73ca9f48443e  bench/spin/mapping_check.py
24cb8c73fdb26a9dd782bfb77acd766444100cf0b433dfb64009dd600eabff5d  bench/spin/results/mapping_check.json
3d877597ebad606678b648ae7f7005638e9dd9793c1e1bed3e84160edbc76083  bench/methods/results/n4.json
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
49dc5a049f5a83ee8c4df215ac4ea407201ef9553f3557c974885465692ce002  bench/methods/results/mps/n4_64_2.json
e9017687d5b630ee6754617935a522b1b4850b3212525732a8f4afab40ab901c  bench/methods/results/mps/n5_64_2.json
51dd18beadab7d8d57dbe4b54ce06403942913d9c38a02c8034d3f01e0b87005  notes/2026-12-19-mps-convergence.md
```
