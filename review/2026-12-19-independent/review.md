> **Archived copy.** Exported on 19 December 2026 from the Claude Docs review written during this session (revision 19) and committed unchanged apart from the chart, now `obs3.png`, and the location of the validation files. Later work corrected several statements here; see [the purified-MPS note](../../notes/2026-12-19-mps.md) and [the convergence note](../../notes/2026-12-19-mps-convergence.md). In particular: the polaron-frame spin–mode 1 negativity is suppressed to about 3×10⁻⁷, not zero (already amended below); the spectator "14 standard errors" came from the zero-time sample; the five-ion gap peaks near 6.4 periods, not in the first three; the time-average error bar was invalid; and the bond-dimension proxy from two Fock starts understated thermal states.

# Review of concept/spin-mode-network

Dec 19, 2026 · @Ulrich Warring

## Scope and verified state

The review covers `concept/spin-mode-network` at `7309e8d3ace753c699ea6ed834665cefe38870d7`, confirmed as the live remote head on 19 December 2026. The branch adds 6 commits (50 files, +5,863 lines) directly on `main` at `d9a2e69`.

- `main` holds only the two founding commits. Fourteen other branches carry the rest of the sandbox as one linear stack, from `repro/fig2-archive` up to `study/two-detuning-transfer` (45 commits ahead of `main`). None of them is merged.
- The review used git reads only. The GitHub API (issues, pull requests) was not reachable from this session, so PR discussion was not read.
- Nothing was pushed, merged, published or deployed. The branch was not modified. All independent work sits in a separate package (last section).

Reproducibility checks at the commit, with NumPy 2.5.3, SciPy 1.18.1 and Node 22:

| Check | Result |
| --- | --- |
| `build.py` output against committed `index.html` | byte-identical |
| `node --test explorer/*.test.js` | 14 of 14 pass |
| `test_reference.py`, `test_entanglement.py` | 6 + 6 pass |
| `highcut.py --self-test`, `numerics` pytest | pass; 11 + 3 subtests |
| `verify_notes.py` for both notes (network at `0364d79`) | both DFN timestamps verify, 29 and 38 file hashes |
| `tools/scan.py` | refuses to run without the private pattern file |
| `check_ui.py` (Playwright) | not run |

## Executive assessment

**Recommendation: do not merge as it stands; merge as a labelled exploratory instrument after the major corrections below.** The code is correct for the model it implements. The physics framing claims more than that model and representation support.

- **The numbers are right.** An independent solver (closed-form displacement elements, own partial trace, finite-difference current check) reproduces the two-ion table to all six printed decimals, and the formation bounds hold on 3,000 random two-qubit states against Wootters’ exact value.
- **The state shown is not the state behind Fig. 2(a).** The explorer’s Table III nominal model departs from the digitised published lines by 0.084, 0.157 and 0.054 RMS in ⟨σz⟩ for one, two and three ions (two ions: up to 0.43). The cursor sits on the published curve but the network belongs to a different trajectory.
- **Mode-resolved entanglement and currents depend on the lab-frame split.** In the equivalent polaron frame the same σz(t) carries spin–mode 1 negativity of only about 3×10⁻⁷ (lab: 0.038), and every spin-up current is a carrier term. The headline “mode 1 leads in entanglement” and “mode 2 drains the spin” are statements about a chosen tensor-product basis, not invariants.
- **The time-dependent spoke count does not track D\_eff.** Across a two-ion detuning scan D\_eff ranges 1.41–4.99 while N\_corr stays at 1.75–1.91; for one ion N\_corr is identically 1.
- **Of the three observations,** the MI/LN rank reversal is real but explained by the unequal thermal occupations; the current reversal is the trivial sign change at a turning point and survives only 51% of parameter draws; the three-ion collective negativity is converged (0.2377) and a weak pairwise edge grows with cutoff to about 4×10⁻⁴ instead of vanishing.

**Answer to the central question:** as built, the graph adds model-conditional, frame-dependent detail rather than a measure of emergent complexity complementary to D\_eff. One quantity it already computes, the share of spin–environment information visible in pairs (W/I), anticorrelates with D\_eff (r = −0.97 over seven detunings) and is worth pursuing as a hypothesis.

## Scientific findings

One critical, four major, six minor and three exploratory findings. Each gives evidence, physical consequence and remedy; the numbers are in the next section.

### Critical

**C1. The network is not the state underlying Fig. 2(a).** Evidence: the nominal model differs from the digitised ED lines by 0.084 / 0.157 / 0.054 RMS (N = 1/2/3). Neither the exact exponential nor the archived fourth-order displacement polynomial (found on `repro/effective-dimension`) closes the gap. Shifting parameters within or near their Table III uncertainties does: N = 1 falls to 0.015 (η 0.531, n̄ 0.75, clock −0.4%), N = 2 to 0.042 (η −1.5%, n̄₁ 0.14, n̄₂ 0.96, clock −1.7%). Consequence: any instant-specific statement (“at three periods mode 1 leads”) is a prediction for one nominal parameter point, and the same instant on the published curve corresponds to a different state. Remedy: stop calling the view synchronised with Fig. 2(a); show the model–reference residual in the plot; offer a “fitted to Fig. 2(a)” preset beside the nominal one; state every observation as conditional on a parameter set.

### Major

**M1. Mode-resolved entanglement and currents are basis statements.** The spin flip `σ₊ e^{iΣηⱼ xⱼ}` becomes a bare `σₓ` after the spin-conditioned displacement U = exp(−iσ\_z Σηⱼ xⱼ/2), which leaves σ\_z and P↑ untouched. In that polaron frame at 3.00 periods, spin–mode 1 negativity is suppressed to about 3×10⁻⁷ (lab 0.038; my projected-displacement transform gave 0, a unitary truncated transform gives 3.03×10⁻⁷), spin–mode 2 is 0.0135, and the net current is entirely carrier. Consequence: “mode 2 drains the spin” and the MI/LN rank reversal are not observables. The lab split (internal × motional) is a defensible choice, the spin–boson reading suggests the other. Remedy: name the frame in every view, add a polaron toggle, and describe currents as “in the bare Fock basis”.

**M2. N\_corr is not a time-resolved counterpart of D\_eff.** N\_corr is bounded by the number of modes and is identically 1 for one ion, whatever D\_eff. Over seven detunings for two ions D\_eff spans 1.41–4.99 while N\_corr spans 1.75–1.91 (r = −0.27). Remedy: drop the claimed connection, or replace N\_corr by a quantity that can carry Hilbert-space spread (see Research directions).

**M3. The highlighted current reversal is selected at a turning point.** P↑ peaks at 2.977 periods, between the two chosen samples, so the net sign change is guaranteed by the choice of times; the note says as much but the README presents it as a finding. Under Table III uncertainties only 51% of draws keep the +/− pattern at those fixed times. The robust content is narrower: the mode-2-only channel is negative and the carrier falls in 100% of draws. Remedy: present the channel decomposition at the turning point (carrier +0.211 balanced by mode 2 −0.201), not the net sign.

**M4. The browser three-ion preset hides the pairwise edge.** At cutoff 6 all six pairs are PPT and the UI prints “No pair is resolved at this cutoff”. Converged (cutoff 13–14), spin–mode 2 carries 4.0–4.3×10⁻⁴ at 2.95–3.00 periods. The joint value is already converged at cutoff 6 (0.2385 against 0.2377). Remedy: ship a cached cutoff-14 three-ion run for the default view; label cutoff-6 live runs as qualitative.

### Minor

1. **MI and LN widths use different scales** (18√I against 34√E\_N), yet the README invites comparing them; the square root also compresses a 600:1 ratio to 25:1.
2. **A missing LN edge means “PPT”, not “no entanglement”.** Draw undetected pairs distinctly (thin dashed) from pairs below the noise floor.
3. **Mode–mode arcs are spin-mediated.** The Hamiltonian has no mode–mode term. The two-ion mode–mode negativity (0.003) is genuine entanglement generated through the spin; most mode–mode MI is not. Say so in the key.
4. **The formation band is wide** (0.115–0.494 ebits at 2.95 periods). The upper bound comes from one natural ensemble; it cannot rank instants.
5. **Lamb–Dicke scale:** 0.54 is applied at 0.724 MHz (N = 1) and at 0.707 MHz (N ≥ 2); the archived optical constants give 0.531. The paper initialises |↓⟩; the explorer uses ↑. At ω\_z = 0 this only flips signs; with detuning the sign convention must be explicit in exports.
6. **The thermal state is renormalised inside the cutoff.** At cutoff 6 for three ions 1.7% of the weight is removed and redistributed, so a cutoff change alters the initial state as well as the dynamics.

### Exploratory

1. One-way discord (spin measured) ranks the modes like MI (mode 2: 0.107, mode 1: 0.062 bits at 3.00), not like LN. The non-classical part of the correlation sits with the hot mode while the entanglement sits with the cold one.
2. Only 22–46% of each spoke’s MI is readable from σ\_z × Fock-number statistics, more for the hot mode.
3. Sum of spokes over joint information, W/I, falls from 1 (N = 1) to 0.41 (N = 2) and 0.16 (N = 3): information moves into multi-mode correlations. This is the most promising thread (Research directions).

## Independent numerical evidence

All results come from `indep.py`, written for this review without importing repository code. Verified results are marked as such; everything else is a model statement for the parameter set named.

### Reproduction of the branch (verified)

Two ions, Table III nominal, cutoff 20, samples 59 and 60. Every quantity in the entanglement note’s table and the network note’s table agrees to the printed six decimals: spin projection, three MI edges, I(spin:all), three pairwise and the joint log-negativity, both formation bounds, four signed currents, and D\_eff = 3.664205. The current sum matches a central finite difference of P↑ to 3×10⁻¹⁰. Formation bounds: zero violations on 3,000 random mixed two-qubit states of rank 2–4 against Wootters; the lower bound is tight on average (0.206 against 0.229), the eigen-ensemble upper bound is not (0.490).

### Model against the published Fig. 2(a) lines (verified)

| Ions | Branch preset, RMS / max | Archived P₄ displacement, η = 0.531, RMS | Best nearby parameters, RMS |
| --- | --- | --- | --- |
| 1 | 0.084 / 0.25 | 0.091 | 0.015 |
| 2 | 0.157 / 0.43 | 0.157 | 0.042 |
| 3 | 0.054 / 0.15 | 0.052 | not fitted |

A COM-normalised Lamb–Dicke convention (η₁ = 0.54 for the COM mode) is worse: 0.234 for two ions, 0.159 for three. The branch’s end-ion convention is the better reading of the supplement. The one-ion residual matches the unexplained 0.095 already flagged in the `main` README.

### Observation 1: two ions, MI and LN rank the modes oppositely

The reversal is real, cutoff-stable and survives the Fig. 2(a)-fitted parameters. It follows the thermal occupations.

| State at 3.00 periods | MI mode 1 / 2 (bits) | LN mode 1 / 2 | Discord mode 1 / 2 |
| --- | --- | --- | --- |
| Nominal, n̄ = 0.3, 1.0 | 0.177 / 0.241 | 0.038 / 0.012 | 0.062 / 0.107 |
| Fitted to Fig. 2(a) | 0.197 / 0.287 | 0.091 / 0.021 | 0.073 / 0.124 |
| n̄ swapped, 1.0, 0.3 | 0.268 / 0.099 | 0.0016 / 0 | 0.135 / 0.026 |
| n̄ = 0.3, 0.3 | 0.224 / 0.174 | 0.058 / 0.036 | 0.077 / 0.066 |
| n̄ = 1.0, 1.0 | 0.160 / 0.129 | 0 / 0 | 0.078 / 0.054 |
| Pure, n̄ = 0, 0 | 0.079 / 0.301 | 0.151 / 0.375 | 0.031 / 0.142 |

Mechanism: the carrier Rabi frequency depends on each mode’s Fock number, so the spin becomes correlated with the hot mode’s thermal distribution. That correlation is large but mostly classical or discord-like, and mixing destroys negativity. In these controls MI leans to the hotter mode and LN to the colder one, though five settings establish no general rule; equal occupations remove the reversal; at n̄ = 1 both pairs are PPT while MI stays at 0.13–0.16 bits. In the polaron frame the reversal disappears (M1).

### Observation 2: current reversal between 2.95 and 3.00 periods

Cutoff is not the issue: from cutoff 10 to 20 every channel moves by at most 1.0×10⁻³ µs⁻¹. Parameters are.

- P↑ has its local maximum at 2.977 periods. There the carrier (+0.211 µs⁻¹) and the mode-2-only channel (−0.201) balance; mode 1 (−0.020) and the joint flip (+0.010) are small.
- The mode-2 channel is dominated by single-phonon changes (Δn₂ = +1: −0.118 at 2.95, −0.162 at 3.00).
- Monte Carlo, 200 draws over Table III uncertainties (ω₁, ω₂/ω₁, Ω, n̄₁, n̄₂) plus ±3% on η, fixed physical times: net +/− pattern kept in 51%; mode-2 channel negative at both times in 100%; carrier larger at 2.95 than at 3.00 in 100%. Net current at 2.95 periods spans −0.29 to +0.71 µs⁻¹ (5th–95th percentile).

Verdict: a qualitative hypothesis (“the carrier stalls while the mode-2 sideband drains”) is supported; the reversal at those two times is not a robust observation.

### Observation 3: three ions, collective against pairwise negativity

The collective value survives convergence completely; the pairwise picture changes with cutoff. Spin versus all modes is converged to 10⁻³ already at cutoff 6 (0.2385 to 0.2377 at 3.00 periods). The branch’s cutoff-11 value (3.164×10⁻⁴) is reproduced exactly.

![Three ions: the only pairwise edge appears from cutoff 10 and settles near 4.3×10⁻⁴ (independent ED, Table III nominal three-ion model, spin up; obs3.py, cutoffs 6–14)](obs3.png)

Only the spin–mode 2 pair is ever NPT; every other pair, including all mode–mode pairs, stays PPT at all cutoffs. At 6.5 periods the same pair is PPT up to cutoff 13 and reaches 1.8×10⁻⁵ at cutoff 14, so the weak edges are not converged even there; the joint value is 0.287 throughout. The gap between joint and pairwise negativity is therefore robust, but it is bipartite (spin against the rest) and says nothing yet about genuine multipartite entanglement. Retained thermal weight rises from 0.983 (cutoff 6) to 0.9999 (cutoff 14).

### Frame dependence (counterexample)

Two ions, cutoff 20. The polaron transform reproduces σ\_z exactly and maps the flip block to Ω/2 times the identity to machine precision on n ≤ 8.

| 3.00 periods | Lab frame | Polaron frame |
| --- | --- | --- |
| ⟨σ\_z⟩ | 0.4974 | 0.4974 |
| MI spin–mode 1 / 2 (bits) | 0.177 / 0.241 | 0.103 / 0.235 |
| LN spin–mode 1 / 2 | 0.038 / 0.012 | 0.000 / 0.0135 |
| LN spin vs all | 0.341 | 0.315 |
| Currents carrier / m1 / m2 / both (µs⁻¹) | +0.046 / −0.022 / −0.234 / +0.009 | −0.201 / 0 / 0 / 0 |

### Does the time-resolved graph track D\_eff?

Window 5–13 periods, 41 samples, cutoff 12 (N = 2).

| Setting | D\_eff | Mean N\_corr | Mean W/I | Std ⟨σ\_z⟩ |
| --- | --- | --- | --- | --- |
| N = 2, ω\_z = 0 | 3.67 | 1.90 | 0.41 | 0.196 |
| N = 2, ω\_z = 0.25 MHz | 4.99 | 1.88 | 0.36 | 0.221 |
| N = 2, ω\_z = 0.5 MHz | 4.89 | 1.75 | 0.38 | 0.160 |
| N = 2, ω\_z = 0.75 MHz | 4.44 | 1.88 | 0.36 | 0.107 |
| N = 2, ω\_z = 1.0 MHz | 3.68 | 1.91 | 0.41 | 0.130 |
| N = 2, ω\_z = 1.5 MHz | 2.09 | 1.88 | 0.50 | 0.180 |
| N = 2, ω\_z = 2.0 MHz | 1.41 | 1.86 | 0.58 | 0.110 |
| N = 1, η = 0.2 / 0.54 / 0.9 | 3.21 / 2.89 / 2.56 | 1 / 1 / 1 | 1 | 0.23 / 0.32 / 0.31 |
| N = 3, ω\_z = 0 / 1.0 MHz (cutoff 6) | 6.20 / 7.94 | 2.49 / 2.73 | 0.16 / 0.18 | 0.121 / 0.099 |

Over the seven two-ion detunings: Pearson r(D\_eff, N\_corr) = −0.27, r(D\_eff, W/I) = −0.97, r(D\_eff, spin entropy) = 0.75. Seven correlated points from one scan make the W/I result a hypothesis, not a finding.

## Implementation findings

No correctness bug was found in the Python reference or the browser solver. The findings concern presentation, coverage and maintenance.

| File and function | Finding | Remedy |
| --- | --- | --- |
| `explorer/app.js`, network drawing (lines 145–151) | Edge width is 18√I for MI and 34√E\_N for LN; thresholds 10⁻¹⁰ and 10⁻⁹. The two views look comparable but are not. | One documented scale per quantity, printed on the key; a dashed style for PPT-undetected pairs. |
| `explorer/app.js`, `metric()` (line 197) | MI bars are normalised to 2 bits for every pair; mode–mode MI is not bounded by 2. Current bars use πΩ, which a single channel can exceed. | Normalise per pair type; show clamping explicitly. |
| `explorer/app.js`, correlation summary (line 226) | Prints N\_corr beside D\_eff (“Eq. 5”), inviting a comparison M2 shows is unfounded. | Separate them or add the caveat on screen. |
| `explorer/app.js`, entanglement info (lines 222–224) | The cutoff-11 value is shown only at samples 59 and 60; elsewhere the cutoff-6 preset prints “No pair is resolved”. | Cached converged three-ion run (M4). |
| `explorer/solver.js`, `prepare()` (line 148) | Dimension cap 882 limits three ions to cutoff 6. | Fine for live exploration; the default view should come from a cached high-cutoff run. |
| `explorer/presets.py`, `preset()` | η = 0.54 at the first mode frequency for all N (0.724 vs 0.707 MHz); end-ion equal-mass amplitudes; spin up. | Derive η from one stated constant (archived: 0.531 at 0.724 MHz); record the isotope approximation and spin convention in the config. |
| `numerics/clos_ed.py`, `_thermal_weights()` (pinned) | Renormalises the thermal state inside the cutoff, so a cutoff scan changes the initial state too. | Report retained weight beside every cutoff comparison; optionally offer unnormalised weights. |
| `explorer/entanglement.py`, `entanglement()` | Bounds correct. Lower bound could add the realignment (CCNR) criterion; upper bound is one ensemble. | Optional: optimise the upper bound over ensemble rotations. |
| `explorer/reference.py`, `reference()` | Sound, with a current-balance assertion. Degeneracy is flagged, not handled. | Keep; add the frame option for the polaron comparison. |
| `.github/workflows/tests.yml` (unchanged) | Runs only `numerics` pytest. The 26 explorer tests (about 20 s) and the byte-identical build check are outside CI. | Add a job for Node tests, Python tests and `build.py` + `cmp`. |
| `explorer/index.html` (462 kB) | Built artefact with embedded caches committed beside its sources; every data change rewrites it. | Keep for offline use, but enforce rebuild equality in CI. |
| `tools/scan.py` | Cannot run without the private pattern file, so a third party cannot repeat the scan. | Ship a public minimal pattern set and note what the private set adds. |
| `tools/verify_notes.py` | Byte-identical copy of the file on `study/three-beat-prediction`. | Keep one copy after integration. |
| `check_ui.py` | Not run here (needs Playwright + Firefox); mobile layout from 320 px is claimed, not independently verified. | Run in CI headless, or record screenshots. |

## Corrections before integration

Items 1–5 are required; 6–9 are strongly advised.

1. **Reword the claims.** README and notes: “model prediction at Table III nominal values, not the state behind Fig. 2(a)”; replace “synchronised” with “plotted beside”. Show the model–reference residual on the trace.
2. **Add a fitted preset** (or a parameter band) and re-state each observation for both parameter sets.
3. **Name the frame.** Label LN and currents as lab-frame, bare-Fock-basis quantities; add the polaron comparison as a toggle or at least as a documented counterexample in the notes.
4. **Remove the D\_eff link for N\_corr**, or keep N\_corr only as “evenness of spokes” with W and W/I beside it.
5. **Replace the current-reversal demo** by the channel balance at the turning point (2.977 periods) and the Monte Carlo statement that only the channel structure is robust.
6. **Three-ion default from a cached cutoff-14 run;** cutoff-6 live runs marked qualitative; retained weight printed beside every cutoff.
7. **Visual encoding:** one scale per quantity on the key; a distinct style for PPT-undetected pairs; spin-mediated note on mode–mode arcs.
8. **CI:** explorer tests and the byte-identical build check.
9. **Provenance:** state η, spin convention, isotope approximation and thermal normalisation in every export; confirm with the rights holders the licence for `figure.json`, which digitises the authors’ published artwork.

## Integration strategy

Integrate through true merge commits after the corrections land as new commits on the branch; never squash or rebase. The network note’s manifest verifies only at `0364d79`, and its DFN timestamp binds that state, so that commit must stay reachable.

1. **Decide what “main” is.** `main` holds two commits; the sandbox’s history is the linear stack ending at `study/two-detuning-transfer`. Bring that stack into `main` first (it fast-forwards), so the explorer joins the existing D\_eff and Fig. 2 work rather than a stale base.
2. **Tag the evidence commits** before merging: `3463196` (concept), `0364d79` (network note), `7309e8d` (entanglement note).
3. **Merge `concept/spin-mode-network` with `--no-ff`.** A trial `git merge-tree` against the stack tip conflicts only in `PROVENANCE.md`, `tools/scan.py` and `tools/scan_allow.json`; all three resolve as unions. `tools/verify_notes.py` and `numerics/clos_ed.py` are byte-identical on both sides.
4. **Share one numerical core.** Move the dense state builder, partial trace, entropy, negativity and current routines into `numerics/`, used by `explorer/reference.py`, `experiments/a2_participation.py` and the D\_eff scripts. Add the archived fourth-order displacement as an explicit operator option, so “historical” and “exponential” runs are one flag apart.
5. **Write one conventions file:** frequency units (MHz vs angular), spin sign and initial state, the single η constant, end-ion amplitudes, thermal normalisation, frame.
6. **Tests worth adding:** closed-form displacement elements; polaron invariance of σ\_z; current balance against a finite difference; a three-ion negativity regression at cutoff 14; the model–Fig. 2(a) residual as a pinned number that changes only deliberately.
7. **Keep the provenance layers visible:** published measurements, digitised historical numerics and new model output stay in separate files and colours, as the branch already does.

## The central question and research directions

The three views do not yet reveal effective complexity; they decorate one parameter point in one frame. Correlations and currents are pairwise, basis-bound and bounded by the number of modes, whereas D\_eff counts energy eigenstates. The approach becomes useful once it tracks how information leaves the pairs, and once it is tied to D\_eff by an identity rather than by analogy.

1. **Use the return probability as the time-resolved partner of D\_eff.** For a non-degenerate spectrum the long-time average of |⟨ψₖ(0)|ψₖ(t)⟩|² equals Σ|c|⁴, the inverse of each component’s participation number. Its running average converges to the Eq. (5) ingredients, and its approach time is an equilibration time. This is the direct dynamical counterpart the branch is looking for.
2. **Track information delocalisation, not spokes.** The tripartite information I₃ = I(S:1) + I(S:2) − I(S:12) is already computable: at 3.00 periods (two ions) it is 0.418 − 0.833 = −0.415 bits, i.e. synergistic. Negative I₃ is a standard scrambling diagnostic. W/I, I₃ and conditional mutual information I(S:j | rest) are the quantities to test against D\_eff across N and ω\_z.
3. **Replace “collective” by a genuine multipartite test.** For three ions, genuine multipartite negativity (an SDP over PPT mixtures) separates spin-versus-all entanglement from genuine three- or four-party entanglement.
4. **Connect to something measurable.** Spin tomography (adding ⟨σₓ⟩, ⟨σ\_y⟩ to the existing σ\_z readout) gives the spin entropy S(t) directly; the experiment then constrains part of the spin–environment information. Sideband spectroscopy at chosen times could test the predicted Fock-number correlation with the hot mode behind Observation 1.
5. **Report frame-aware results.** Show lab and polaron quantities side by side; differences between them are themselves a measure of how much the story depends on the internal/motional split.
6. **Show uncertainty bands.** Propagate Table III uncertainties to every displayed quantity; at a turning point a single trace overstates what is known.
7. **Tighten E\_F from above** by optimising over ensemble rotations; at present the band (factor of 4) cannot rank instants.

Quantum discord adds little beyond MI here (it ranks modes the same way); conditional and multipartite information and the return probability add most.

## Validation package

The independent scripts, logs and result files sit beside this file in `review/2026-12-19-independent/` (first delivered as `clos-review-validation.zip`). Its README maps each script to the finding it supports. Main numbers can be regenerated in minutes on two cores; the three-ion cutoff-13 and cutoff-14 runs take about 10 and 19 minutes.

Not done: browser-level checks with Playwright, a visual check on a phone, the private scanner run, and reading the pull-request discussions (API not reachable). The Fig. 2(a) parameter fits are local minima from a few starts, not a global fit with uncertainties.

## Consolidation into main and Pages deployment

**Both pull requests are ready to merge; deployment should wait for one provenance decision.** A trial integration of all 16 open PRs (local scratch branch, nothing pushed) merges with four mechanical conflicts, passes every test, and verifies all 29 DFN-timestamped notes at their own revisions.

### State of the two pull requests (19 Dec 2026, 11:55)

| PR | Head → base | Commits, files | CI | Assessment |
| --- | --- | --- | --- | --- |
| [#17](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/17) | `concept/spin-mode-network` @ `f7907ad` → `main` | 7, 56 | unit and explorer pass | Addresses the required corrections: caption naming the bare spin–Fock basis, model−reference readout at the cursor, width keys, dashed unresolved links, D\_eff relabelled as fixed participation, CI for tests, build and the three DFN notes. Its consolidated review also corrects two overstatements in this doc (frame suppression, not zero; no general hot/cold rule), now amended above. |
| [#18](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/18) | `study/spin-mode-prediction` @ `8e8fdd8` → `concept/spin-mode-network` | 3, 24 | unit, explorer, replay pass | A preregistered test of the W/I hypothesis from this review. Result negative: MAE gain 0.000312 against 0.002 required, and −0.000022 with other early predictors. Branches from `7309e8d`, merges into `f7907ad` without conflict. Keep it: a sealed negative result belongs in the record. |

Both are still drafts, with no review comments. Deferred by #17 and correctly so: a converged three-ion cache, a fitted preset, a frame toggle, and a multipartite witness.

### Trial integration (local only)

Starting from the stack tip `study/two-detuning-transfer` (`cecf0b0`), merging #17 and then #18 with `--no-ff` gives 57 commits on top of `main`.

- Conflicts: `README.md`, `PROVENANCE.md` (both sides add sections), `tools/scan.py` (keep the stack’s PDF check, which already chains to the timestamp check), `tools/scan_allow.json` (union of both allowlists; the #18 merge repeats this file only).
- Tests on the merged tree: 97 historical tests + 3 subtests, 14 Node, 18 explorer Python, the spin-prediction replay, and a byte-identical `index.html` rebuild.
- All 28 notes with `verify_notes.py` verify at the commit that added them and are byte-unchanged at the merged head; the Fig. 2 archive note verifies with its own script.

### Merge order

1. **Merge #18 into `concept/spin-mode-network`** (merge commit). Clean; CI green.
2. **Bring the stack into `main` bottom-up**, #2 to #16, each with “Create a merge commit” and each next PR retargeted to `main`. Review each on its own merits as #17’s review advises.
3. **Merge `main` into `concept/spin-mode-network`** and resolve the four conflicts as above (union, keep both README sections under one contents list). Rerun CI on the branch.
4. **Merge #17 into `main`** with a merge commit.
5. **Then add Pages** in a separate small PR (below).

Guard rails: disable “Squash and merge” and “Rebase and merge” in the repository settings before starting. The CI finds each note’s revision with `git log --diff-filter=A`, and the manifests bind file bytes at those revisions; a squash would break both. Tag `0364d79`, `7309e8d`, `f7907ad`, `8e8fdd8` and `cecf0b0` first, so deleting branches later loses nothing.

### Deploying the explorer on Pages

Pages is not yet enabled for the repository. The explorer is a single 464 kB offline HTML file with no network requests, so a static deployment is enough.

- **Source:** “GitHub Actions” (Settings → Pages), not a `gh-pages` branch. The workflow rebuilds `index.html` and refuses to deploy if it differs from the committed file, so the public page always equals a tested commit.
- **Layout:** `/` is a short landing page with the commit it was built from and the citation; `/explorer/` is the instrument. Later views (a converged three-ion batch file from `highcut.py`, the prediction result) get their own paths.
- **Draft workflow:** `pages.yml` in the validation package; it runs on pushes to `main` that touch `explorer/`, and on demand.
- **Gate before the first public deploy:** #17 asks for the provenance of the digitised Fig. 2(a) curves to be settled “before any wider release”, and a public page is one. Either clear the reuse of `figure.json` (digitised from the arXiv v2 artwork; the APS version is copyright APS) or deploy first with the overlay switched off and the residual readout hidden.
- **Page text:** keep the “model predictions, bare spin–Fock basis” caption above the fold, and state that three-ion live runs at cutoff 6 are qualitative.

### Outcome, 19 Dec 2026, 12:15

- Merged with merge commits only: #18 into the explorer branch, #2–#16 into `main` bottom-up, `main` back into the explorer branch (`1c4be2f`, four union resolutions, CI green), #17 into `main` (`a9bd464`), and the Pages PR #19 (`ea03359`). All 29 timestamped notes verify at their own revisions; all branches are kept.
- Not possible from this session: pushing tags and changing repository settings (merge methods, Pages source).
- Pages: the build job succeeds; deployment waits for Settings → Pages → Source: GitHub Actions. The site will serve the explorer at `/explorer/` and all 34 notes rendered, including the digitised Fig. 2(a) overlay as decided.
