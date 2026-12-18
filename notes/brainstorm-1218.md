# Brainstorm: three angles on the Clos et al. 2016 spin-boson model (2026-12-18)

Model (published, PRL 117, 170401): spin-1/2 plus N normal modes,
H = sum_j w_j n_j + (wz/2) sz + (Om/2)[ s+ prod_j exp(i eta_j (a_j + a_j^dag)) + h.c. ].
N=1 Fig. 2 point: w1=0.724 MHz, eta1=0.54, Om=0.73 MHz, wz=0, nbar=0.8, nc=20. Dimension 2(nc+1)^N: 42, 882, 18522 for N=1..3.
Baseline: dense `eigh` (code pinned from 6ff363c). Accuracy reference everywhere: dense ED, not the paper.

Provenance: the option lists were drafted with an AI language model (a university-hosted chat model, 2026-12-18, one prompt per angle,
only the published model above was given), then edited by an AI assistant (Claude Sonnet 5.5) and are to be checked by the author.
Runtimes and costs below are the draft's estimates **[inferred, not measured]**; the first experiments replace them with measurements.
No literature search was done for this note; ED/Krylov, MPS/TEDOPA, ML-MCTDH and TCL methods are named as candidates only.

## (a) Network mapping and effective dimensionality
| Option | Shows | Cost (N=1..3) | First experiment |
|---|---|---|---|
| a1 Snapshot-overlap graph A_ij=\|<psi(t_i)\|psi(t_j)>\|^2, clusters, spectral gap | revivals as near-duplicate nodes; crude effective dimension vs N | min / 15 min / ~1 h | N=1 dense, 80 snapshots, heatmap and cluster count |
| a2 Participation ratio, spectral entropy, SVD of the trajectory | share of Hilbert space explored vs Haar value (D+1)/2; where nc binds | 5 / 10 / 30-60 min | N=1,2, PR(t) + SVD spectra, rerun nc=10 vs 20 |
| a3 Krylov complexity (Lanczos b_n, K(t)) | spreading rate and plateau; one vs many modes in b_n | 1 / few / 15 min | N=1, 120 steps, full reorthogonalisation |
Recommended first: a2 (cheapest, directly gives "effective dimension"), then a3. Pitfall: PR is capped by nc, always compare two cutoffs.
The state-space graph of H itself (Fock x spin, edges = nonzero matrix elements) fits with a3 as a free by-product.

## (b) Speed limits and correlation spreading
| Option | Shows | Cost | First experiment |
|---|---|---|---|
| b1 QSL budget: Mandelstam-Tamm and Margolus-Levitin times vs time scale of <sz>(t) | whether the dynamics is bound-limited or has slack; phonon dressing of the flip (Om_eff ~ Om exp(-eta^2(2 nbar+1)/2) ~ 0.5 MHz, to be checked) | ~3 h, seconds | N=1,2 pure-state version first |
| b2 Spin-phonon OTOC C_j(t) per mode | how fast spin information imprints on each mode | ~4 h, N=3 ~30 min | N=2, matrix-free forward/backward |
| b3 Mode-mode correlation front, t_ij | light cone or hub-like (all modes switch on through the spin) | ~4 h, N=3 ~30 min | N=2, error bars from fixed sample count |
Recommended first: b1. Pitfall: the thermal start is mixed; use the mixed-state bound or purify (add a thermal-field copy), else the slack is an artefact. Expect hub-like, not nearest-neighbour, spreading: the spin couples to all modes at once.

## (c) Faster solvers vs dense ED
| Option | Shows | Cost | First experiment |
|---|---|---|---|
| c1 Matrix-free Krylov / expm_multiply, deterministic Fock-sum for the thermal state | cost vs dimension; whether the stochastic trace is needed | 2-3 h | N=1..3 vs dense, error vs tolerance |
| c2 Cutoff + symmetry study (nc=8..20; real-symmetric rotation) | boson dimension really needed; memory limit for N=4,5 | 1-2 h | cutoff loop, max error vs ED |
| c3 Polaron / variational ansatz | analytic picture and where it breaks | 3-4 h | N=1 closed form vs ED |
| c4 MPS/TDVP with truncated bosons; GPU (JAX); QuTiP 5 / dynamiqs; Julia | only route to N=5 (2*21^5 = 8.9e6) | days, later | after c1-c2 |
Recommended order: c1, c2 (both cheap, set the baseline table), then c4 TDVP. Dense N=3 nc=20 complex needs ~5.5 GB per copy: harness records peak memory.

## Proposed first sandbox content
`bench/harness.py` + `bench/results.md` (c1, c2 at N=1..3), `experiments/a2_participation.py`, `experiments/b1_qsl.py`; each result with a provenance line (commit, parameters, run time).
