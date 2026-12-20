# Benchmark plan for spin dynamics

19 December 2026 · Initial draft by Claude (Anthropic) at `fa10b22` · Decisions incorporated by OpenAI Codex before the candidate runs

**The one-ion comparison includes the archived numerical trace and the measurements. The tree method uses Julia with MPSDynamics.jl. The signed tests use ±0.700 MHz for one and two ions.** The primary observable is the spin expectation $z(t)=\langle\sigma_z\rangle$. Each method must first agree with a numerical reference for the same model. Experimental residuals address a separate question about that model.

## Reference model and sign convention

Use ordinary MHz and µs throughout. Write $\omega_j$, $\omega_z$ and $\Omega$ for frequencies in cycles per µs, so $U(t)=\exp[-2\pi i (H/h)t]$. Use the [Table III](https://arxiv.org/pdf/1509.07712#page=12) central values in [TABLE3](../bench/methods/propagators.py), equal masses, [end-ion amplitudes](../numerics/chain.py) $b_j$, spin up with $z(0)=+1$, independent thermal modes and $\eta_j=0.54 b_j\sqrt{\omega_1/\omega_j}$. The bare period coordinate is $x=\Omega t$. Score all 131 samples $x=0,0.1,\ldots,13$.

| Ions | First mode (MHz) | Drive (MHz) | Mean occupations in frequency order | 13 periods (µs) |
|---:|---:|---:|---|---:|
| 1 | 0.724 | 0.73 | 0.8 | 17.8 |
| 2 | 0.707 | 0.95 | 0.3, 1.0 | 13.7 |
| 3 | 0.707 | 1.28 | 0.6, 1.1, 0.9 | 10.2 |
| 4 | 0.708 | 1.37 | 0.7, 1.0, 1.0, 1.0 | 9.5 |
| 5 | 0.709 | 1.58 | 0.2, 1.0, 1.1, 0.7, 2.3 | 8.2 |

### Signed tests

Use $\omega_z=0$ for all sizes. For each of one and two ions also use $+0.700$ and $-0.700$ MHz. Compare each sign to its own dense trace and publish $z(+0.700)-z(-0.700)$ for both candidate and reference. Score each trace separately. Averaging the signs can hide a convention error.

The magnitude is 24 kHz below the first bare mode for one ion and 7 kHz below it for two. With $+\omega_z\sigma_z/2$ and spin up, the positive detuning is close to the bare transition that adds one phonon. The negative detuning is close to the one that removes a phonon. Their thermal weights differ. The drive is comparable to the mode frequencies, so this is a convention test without a resolved-sideband approximation. The [retrospective Fig. 2(b) reconstruction](2026-12-18-comparison.md) independently selected +0.700 MHz at an inferred 0.727 MHz drive. Keep the nominal 0.73 MHz one-ion drive here. Table III lists nonnegative detunings. The negative member is a numerical control.

### Exact spin–boson map

In the untruncated oscillator space let $P_d=|\downarrow\rangle\langle\downarrow|$, $P_u=I-P_d$, $D=\prod_j\exp[i\eta_j(a_j+a_j^\dagger)]$ and $V=P_u\otimes I+P_d\otimes D$. The [dense solver](../numerics/clos_ed.py) uses the upper-right block $\Omega D/2$. Since $Da_jD^\dagger=a_j-i\eta_j$, the transformed Hamiltonian is

$$
\frac{VHV^\dagger}{h}=\frac{\Omega}{2}\sigma_x+\frac{\omega_z}{2}\sigma_z+\sum_j\omega_j a_j^\dagger a_j
+P_d\otimes\left[\lambda I-i\sum_j\omega_j\eta_j(a_j^\dagger-a_j)\right],
\qquad \lambda=\sum_j\omega_j\eta_j^2=0.54^2\omega_1.
$$

Bath parity reverses the linear term while preserving the initial thermal state and $z(t)$. It does not reverse the detuning. Keep the **positive** shift on the down branch at both signs. The normalization $\sum_j b_j^2=1$ fixes the shift at a given first-mode frequency. Use the actual value for each chain, e.g. 0.2111184 MHz for one ion and 0.2061612 MHz for two. The shift alone does not fix the strength of the fluctuations.

The initial state $P_u\otimes\rho_{\rm thermal}$ is invariant under $V$. The linear Gaussian bath enters through the shift and

$$
C(t)=\sum_j (\omega_j\eta_j)^2\left[(2\bar n_j+1)\cos(2\pi\omega_j t)-i\sin(2\pi\omega_j t)\right].
$$

The [earlier mapping check](../bench/spin/mapping_check.py) and [saved output](../bench/spin/results/mapping_check.json) cover one ion at **0 and ±0.500 MHz** with cutoff 60 and two ions at **zero only** with cutoff 22. Maximum discrepancies were about $1.04\times10^{-12}$ and $1.43\times10^{-6}$. The script tests both bath parities. The ±0.700 MHz cases are prospective. Verify the transformed model at both signs against the lab-frame solver when preparing the new references. Projection of the displacement at finite cutoff can break exact unitary equivalence.

## Full one-ion comparison

Every candidate has the following three comparisons in stage 0. Publish the nominal prediction, the numerical reference, the observations where available and pointwise residuals. Record a failure or unavailable output explicitly.

| Comparison | Inputs and evaluation | Interpretation |
|---|---|---|
| Numerical accuracy | Candidate versus nominal dense ED on the common 131 times, separately at zero and both signed detunings | Determines the solver pass |
| Archived 2015 numerics | [201 stored points](../numerics/params/ref/1ion_wz0_num_nc20.dat) at zero detuning, $0\le x\le14.7$ | Compare nominal candidate and ED with the stored trace and report the fixed historical replay separately |
| Measured one-ion trace | [All 100 rows](../numerics/params/ref/1ion_wz0_exp.dat) at zero detuning, $-0.05145\le x\le14.35602$ | Plot every point with its supplied error. Flag the single pre-zero observation and score all 99 nonnegative times |

Extend the zero-detuning calculations to the last native time. Interpret the stored abscissa as $x$ and evaluate at $t=x/\Omega$ for each parameter set. Save original row indices and times. Use direct evaluation at the requested times where possible. For fixed-step output on any grid, bracket each requested time, interpolate linearly, check the change on halving the step, and report it separately. Never extrapolate, shift the time origin, rescale the contrast or refit parameters to these data.

For each series record signed residuals (prediction minus stored value), count, unweighted RMS, maximum absolute residual and its time. Also report the common $0\le x\le13$ window (177 numerical, 89 measured) and the 82 measurements in $1\le x\le13$ for comparison with the [figure audit](2026-12-18-comparison.md). Keep the archived errors descriptive given the unresolved difference from the plotted bars. Show the trace and residuals on separate axes. Experimental discrepancies and archive mismatches have no veto over solver accuracy.

For both native grids, include the [fixed retrospective replay](../experiments/fig2_archive.py) with $\omega_1=0.724$ MHz, $\Omega=0.735$ MHz, $\bar n=0.75$ and $\eta=0.531030959547895$. Use its finite-oscillator exponential on levels 0–10 despite the filename. Use the [archived reconstruction](2026-12-18-fig2-archive.md) and [record](../results/fig2_archive/2026-12-18.json) for provenance. Those parameters were inferred from the numerical file. Keep this replay separate from the nominal projected ED and the Gaussian bath. It provides no independent prediction of the archive.

## Candidate methods

### A. Influence-functional tensor network

Use [TEMPO](https://doi.org/10.1038/s41467-018-05617-3) and [PT-TEMPO](https://doi.org/10.1103/PhysRevLett.123.240602) via [OQuPy](https://arxiv.org/abs/2406.16650). Supply the undamped correlation directly through [CustomCorrelations](https://oqupy.readthedocs.io/en/latest/pages/modules.html#oqupy.bath_correlations.CustomCorrelations). This preserves the separate mode occupations without a fitted common temperature or artificial linewidth.

- Couple through $P_d$. In angular units with µs, multiply the system Hamiltonian in MHz, including $\lambda P_d$, by $2\pi$ and supply $(2\pi)^2 C(t)$. The phases in $C(t)$ already contain $2\pi$.
- Keep the entire propagation history since the discrete correlations recur. The main 13-period window needs roughly 400–900 intervals at 0.02 µs. Allow for the longer one-ion diagnostics. Once the correlation is tabulated, the network has no explicit oscillator sites. Compression cost can still depend strongly on spectrum, temperature and memory.
- Sweep steps of 0.04, 0.02 and 0.01 µs, allowing further halving for convergence. Sweep relative singular-value thresholds of $10^{-6},10^{-7},10^{-8}$. Check step size and compression separately. Record peak temporal bond dimension, construction time and per-trace evaluation time. Count construction in a single-trace cost and state any reuse across detunings.

### B. Julia tree tensor network

Use **Julia and [MPSDynamics.jl](https://doi.org/10.1063/5.0223107)**. The [Julia user guide](https://shareloqs.github.io/MPSDynamics.jl/user-guide/) describes `TreeNetwork` and fixed-bond one-site time-dependent variational evolution (TDVP1). Use a genuine branching tree when the mode count permits. Keep chain mapping as a separately labelled diagnostic. Record the Julia version, package version, `Project.toml`, `Manifest.toml`, thread counts and the initial-state construction.

- Use the mapped Hamiltonian with a spin root and oscillator branches. Cross-check against the lab form for one ion. Build the discrete couplings and the down-projector term explicitly. Confirm that the implemented operator acts correctly on small basis states.
- Purify each physical mode with a local auxiliary using amplitudes $\sqrt{p_{jn}}$ for the normalized geometric occupations. Let the Hamiltonian act only on physical indices. Check the initial populations and spin. The implementation must preserve each mode's own occupation. Document how the tree bonds acquire a nontrivial basis from the initial product across modes.
- Compare a balanced tree with a tree grouped by coupling magnitude where distinct. Use three increasing bond caps per layer, two time steps and a local oscillator-cutoff check. Record the shapes, actual bond dimensions and truncation rules. Report Julia compilation separately and include it in cold-start timings. The package's tree support is documented. The custom thermal construction still requires validation.

### C. Non-interacting-blip approximation

Use [NIBA](https://doi.org/10.1103/RevModPhys.59.1) as an approximate control with the same initial spin, thermal kernel and bias convention. Refine the kernel quadrature and evolution grid independently. Comparable drive and bath frequencies give little reason to assume accuracy across revivals. Apply the same tests and keep either outcome.

### Scope

The three candidates retain the scope of the initial draft. HEOM, mean-field and cumulant closures, semiclassical approximations, neural states and further full-vector optimizations are outside this comparison.

## Reference checks and advancement

Use inclusive cutoffs. The error is the largest absolute difference of $z$ on the common grid, with its time. Also report RMS. For self-convergence, the last refinement of **each** numerical parameter must change the trace by at most **0.001**, varying one parameter at a time. Record actual refinement sequences and software settings before evaluating each method. Never tune against the measured trace.

| Stage | Required references | Decision |
|---|---|---|
| 0. One ion | Dense ED at cutoff 22 for 0 and ±0.700 MHz. Check against cutoff 60. Include both native-grid comparisons above | Maximum error ≤ 0.003 at each detuning and self-convergence. Allow one documented convention correction, then stop on failure |
| 1. Two and three ions | Two ions at 0 and ±0.700 MHz, ED cutoffs 16 → 22. Three ions at zero, 13 → 14 (final dimension 6,750). Check the full grid for every case | Maximum error ≤ 0.003 per trace and self-convergence. Stop if unmet within one working day of effort |
| 2. Four and five ions | Zero detuning. Compare cap 96 with cap 64 at 0.05 periods per step in the same large boxes. Use the [prior convergence note](2026-12-19-mps-convergence.md) and [four](../bench/methods/results/mps/n4_64_2.json) and [five](../bench/methods/results/mps/n5_64_2.json) ion records | Require self-convergence and a maximum discrepancy ≤ 0.003 against cap 96. Report reference sensitivity separately and flag unresolved cases for refinement |
| 3. Cost and stress | Synthetic chains of 1–8 ions with mean occupation 1 per mode, then five ions with each Table III mean doubled | Record wall time, peak resident memory and self-convergence. No external accuracy claim beyond five ions |

Report reference cutoff changes at both detuning signs. Earlier checks at zero detuning or selected times cannot certify the new grids. A reference whose own changes obscure a decision leaves the result unresolved. Preserve the draft's stage-2 investigation threshold $\max(0.003,\max_t|z_{96}-z_{64}|)$. Exceeding it triggers a check of both calculations. A large reference change cannot relax the 0.003 accuracy target. The cap-96 runs remain pending. Compare also to the [four-ion](../bench/methods/results/n4.json) and [five-ion](../bench/methods/results/n5.json) random-phase traces, reporting their correlated sampling uncertainty separately.

Advance only after passing stages 0–2 and either matching or beating the five-ion cap-64 cost (about 30 minutes on the original host), or showing at most linear cost growth with ion count and polynomial growth with occupation over the tested regime. Use one BLAS thread, report hardware and total worker threads, and compare like workloads on the same host. A single occupation doubling is a stress test. It cannot establish a scaling law by itself.

## Order and record

1. Run stage 0 for C and A. Keep the zero-detuning historical comparisons separate from the signed tests.
2. Run stage 1 for survivors and start B in Julia at stage 0, then stage 1 if it passes. The two cap-96 reference runs can proceed in parallel.
3. Run stage 2 when the references exist, then stage 3 for survivors. Record failures and any unresolved reference checks.

Store code and one JSON per run in `bench/spin/<method>/` with input SHA-256, revision, full parameters, timing, memory, versions and pointwise outputs. Publish one lab note per method with the paired trace and residual plots. Preserve this protocol and original records. Record any later design changes in a dated amendment before using them.

## Frozen inputs

The manifest covers the solver and mapping check, data and retrospective comparison, and the large-box reference inputs available before the candidate runs. Verify this plan with `python -I tools/verify_notes.py 2026-12-19-spin-benchmark-plan` at the commit adding its receipt.

```sha256
1f2bb3d9f3238d13f438117194c46b0d852f0194d0c399d31dea9426a317d2f6  bench/methods/mps.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
49dc5a049f5a83ee8c4df215ac4ea407201ef9553f3557c974885465692ce002  bench/methods/results/mps/n4_64_2.json
e9017687d5b630ee6754617935a522b1b4850b3212525732a8f4afab40ab901c  bench/methods/results/mps/n5_64_2.json
3d877597ebad606678b648ae7f7005638e9dd9793c1e1bed3e84160edbc76083  bench/methods/results/n4.json
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
0a421161a04da686e33f7b70edbb76f4cd251679501efeb49db1a18040a3ac40  bench/methods/run_mps.py
bb82bfcfac9a102e49a510e9da1b764d20d4042cb0c6f0a6d81e96f3550f5334  bench/spin/mapping_check.py
24cb8c73fdb26a9dd782bfb77acd766444100cf0b433dfb64009dd600eabff5d  bench/spin/results/mapping_check.json
9bb8ebf1029f1f0de06c01702ed332c8864729a4a18a6a368f7169114b9e456c  experiments/fig2_archive.py
a2cab18af89d698edc197ee2fe88e825b58303d7d890be6887a170a4431f2750  notes/2026-12-18-comparison.md
f0de3d9cfbe811acb21ba2623a9ca4c5fda4e993470a0c58971f0e576b3c0e61  notes/2026-12-18-fig2-archive.md
51dd18beadab7d8d57dbe4b54ce06403942913d9c38a02c8034d3f01e0b87005  notes/2026-12-19-mps-convergence.md
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
36b85d340056953fa18a4fd033afdaf6e69cc34f824a66dfc03f569b2c74564f  numerics/params/ref/1ion_wz0_exp.dat
bf952864249c42cf0f3d69272d920988c2b27fb09a88ca6f20710152db58ea3d  numerics/params/ref/1ion_wz0_num_nc20.dat
3d0b17456fe65f1a5963fff827ad4132fb372d06db716987f0c880c8a8d121f0  results/fig2_archive/2026-12-18.json
```
