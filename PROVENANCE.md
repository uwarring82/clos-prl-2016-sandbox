# Provenance
- `numerics/`, `tools/scan.py`, `tools/scan_allow.json`, `LICENSE`, `CITATION.cff`: pinned copy (git archive) of the author's
  reproduction code, source repository commit 6ff363c (2026-12-18, "Local build: ED code, tests, run records, scan, comparison page generator").
  The source project is on the University of Freiburg GitLab (sign-in required). Not a submodule. Changes after the pin are listed below.
- Tests at the pin: `cd numerics && python -I -m pytest -q` gives 11 passed, 3 subtests (numpy 2.x, scipy 1.1x, Python 3.13, macOS arm64).
- The numerical tests are regression pins, not agreement with the paper.
- AI assistance: notes and new scripts are drafted with AI help (Claude Sonnet 5.5 from Anthropic, and a university-hosted GPT-class chat model; Codex where stated per file) and reviewed by the author, except where identified as awaiting review.

## Verify the public numerics

Run `python -I tools/verify_pin.py` from the repository root. This offline
check needs only the Python standard library. The [SHA-256 manifest](tools/numerics.sha256)
covers all 16 files under `numerics/` in the [first public import](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/7b0cbb0b8550/numerics),
including the five reference tables. Later sandbox tests are outside the pin.
The check compares exact bytes, including line endings.

The public import is the comparison point. Independent confirmation of
the upstream revision requires access to the University of Freiburg GitLab
project `clos-prl-2016`. Ask the repository maintainer for access guidance
and cite `6ff363c`. With a checkout of that revision, pass its root as the
optional argument to the [verifier](tools/verify_pin.py).

On 20 December 2026 OpenAI Codex derived the manifest from the Git blobs
at `7b0cbb0`, prepared the verifier and extended the [unit job](.github/workflows/tests.yml)
to check the import and the previously uncovered DFN receipts.

## Origin of the reference files (numerics/params/ref/)
- 1ion_wz0_exp.dat: measured Fig. 2 trace (N=1, wz=0; columns time [unit inferred], sigma_z, error), the experimental data behind the published figure [source: group measurement data, copied into the source code project at the pin].
- 1ion_wz0_num_nc20.dat and old_{1,2,3}ion_nums.txt: the group's 2015/16 numerics (the Fig. 2 filename indicates nc=20, with conflicting numerical evidence below) used as comparison references by the source project. Not output of the new ED code in this repository.
- Rights: published figure data from the PRL; the licence statement for these files is in README.md (CC BY 4.0 as offered by the author, to be confirmed by the rights holders where they differ).

## Two-ion prediction study · 19 December 2026

OpenAI Codex prepared a [prospective protocol](notes/2026-12-19-spin-plan.md)
at `264672367e28`, a [forecast lock](notes/2026-12-19-spin-lock.md) at
`5a8086ed78a2` and the [scored result](notes/2026-12-19-spin-result.md).
All three have separate DFN requests, replies and manifests. The study
uses the complex Hamiltonian and presets from `7309e8d`. Its deterministic
training and evaluation grid excludes the original exploratory scan.
See [replay instructions](results/spin-prediction/README.md). Code is MIT,
new results and notes CC BY 4.0. The scanner accepted each timestamp by
path and SHA-256. Supplementary local patterns were used because the
original private file was unavailable. The receipts demonstrate existence
of digests by issuance. The committed order and calculation record are
separate evidence for the temporal design.

## Changes after the pin
- bench/harness.py: first draft by an AI model (a university-hosted GPT-class chat model, build job 2026-12-18 10:55), reviewed and run by Claude Sonnet 5.5; sha256 prefix 49faab4e. Spec: fixed physics w1=0.724 MHz, eta1=0.54, Om=0.73 MHz, wz=0, nbar=0.8, mode frequencies and amplitudes from numerics/chain.py for every N (a solver benchmark, not a reproduction of the paper's N-dependent parameters).
- bench/results.md and results.jsonl: first run 2026-12-18, N=1,2, nc=6,10, Mac (arm64), `python -I bench/harness.py --N 1 2 --nc 6 10 --methods mf_exact mf_sampled`. Peak MiB is the whole subprocess (about 68 MiB is the Python+numpy baseline). Matrix-free is 10^3 to 10^4 times slower than dense at these small dimensions (Python loop over times and Fock states); error against dense ED: exact mode <= 5e-6 (omitted probability cutoff 1e-6), sampled mode (R=20) 0.06-0.24.
- tools/scan.py: added ".jsonl" to TEXT_EXT so benchmark records are scanned as text (one-token change).
- tools/scan_allow.json: "other" += checkout@v4, setup-python@v5 (GitHub Actions pins). tools/strip_png_text.py (new): removes PNG text chunks before scanning.
- experiments/a2_participation.py, experiments/b1_qsl.py: AI-drafted (university-hosted GPT-class model, 2026-12-18 ~11:05), reviewed and run by Claude Sonnet 5.5. results/ holds the Mac scratch outputs (nc=10, N=1,2), notes/first-results-1218.md the reading.

### Figure 2 numerical reconstruction

OpenAI Codex prepared the [replay](experiments/fig2_archive.py), its
[tests](numerics/test_fig2_archive.py), [run record](results/fig2_archive/2026-12-18.json),
[lab note](notes/2026-12-18-fig2-archive.md) and verification material.
Human review is pending. Commit `c42f4f2` contains the code used for this record.
The two solvers, original data, parameter file and historical regression test
are unchanged. The new test lives beside the original tests so the existing
test job discovers it. The JSON reports a null commit for untracked or
modified inputs or when Git is unavailable.

### DFN timestamp

[DFN](https://doku.tid.dfn.de/de:dfnpki:zeitstempeldienst) granted the
[RFC 3161 request](notes/timestamps/2026-12-18-fig2-archive.tsq) at
**2026-12-18 11:20:45 UTC**. The request contained the SHA-256 digest of
the Markdown bytes and a random nonce. The [signed response](notes/timestamps/2026-12-18-fig2-archive.tsr)
contains the timestamp and certificate chain. This establishes that the
note's digest existed by that time. The recorded execution time, authorship
and historical attribution require separate evidence.

Run `python -I tools/verify_fig2_note.py` from the repository root.
Compare the embedded root fingerprint to the
[DFN-Verein Community Root CA 2022 listing](https://doku.tid.dfn.de/de:dfnpki:dfnpki_root_certs#dfn-verein_community-pki).
The verifier pins that fingerprint, checks the signature and certificate
validity at issuance, checks the nonce against the request, and verifies the
note itself. It performs no online revocation check. The note binds the exact
JSON bytes. That record identifies the input files and source by SHA-256.
If the code changes, use the review revision containing the original note
and record for this verification.

The repository scan accepts the two binary timestamp objects by exact path
and SHA-256 only. The allowlist also identifies the public source references.
Keep this note and its evidence immutable. Give later findings a new dated
note, run record and timestamp.

### Figure comparison and later lab notes

[Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)
separates the comparison to the authors’ figure paths from the original
numerical replay. OpenAI Codex prepared the [comparison](notes/2026-12-18-comparison.md),
PDF, script and results on 18 December 2026 for human review. The report
redraws the data. The source paper retains its original rights. PR #2
and its DFN evidence remain unchanged.

DFN granted the [comparison timestamp](notes/timestamps/2026-12-18-comparison.tsr)
at **2026-12-18 11:53:30 UTC**. The [request](notes/timestamps/2026-12-18-comparison.tsq)
contains a nonce and the SHA-256 imprint. Run
`python -I tools/verify_notes.py 2026-12-18-comparison`. This offline
verifier checks the response against the request and original Markdown
at the signed time, pinning the DFN root listed above. It then verifies the
manifest in the note. It does not check revocation online. Use the original
revision if a hashed input later changes. The PDF was inspected visually
and checked for attachments, active actions, links and metadata. The scanner
accepts only its reviewed path and digest. Local supplemental rules were
used with the public scanner because the private patterns were unavailable.

### Figure 3 provenance and selection checks

OpenAI Codex prepared the [second note](notes/2026-12-18-fig3.md),
six scripts and [run records](results/fig3/) for human review, following
the comparison in `4f6f739`. The inputs include public data from the
[legacy collection](https://github.com/uwarring82/iontrap-dynamics/tree/b7f1d7bea783d98119781ff2966b3939f9958346/legacy/clos%202016%20prl).
The scripts check the input digests before comparison. The four-ion tail
check uses the stored four-ion results as its direct input. The original
references and solver files remain unchanged.

DFN granted the [Figure 3 timestamp](notes/timestamps/2026-12-18-fig3.tsr)
at **2026-12-18 12:08:38 UTC**. The [request](notes/timestamps/2026-12-18-fig3.tsq)
and 13 hashes in the lab note can be checked with
`python -I tools/verify_notes.py 2026-12-18-fig3`. The same verification
scope and local scanning limitations as above apply. The test job checks
both notes, runs the one-ion archive calculation and checks reported
coverage, discrepancies and input links in the signed records. Full PDF
analysis and the larger diagonalizations run separately.

### Historical plotting inputs and the effective dimension

The [December 18 investigation](notes/2026-12-18-deff.md) follows the
Figure 3 study at `394eebf`. OpenAI Codex prepared the reconstruction for
human review. [Numerical results](results/deff/replay.json) and the
[figure checks](results/deff/figure.json) were committed at `5d97d0b`.
The [source record](results/deff/sources.json) identifies the two earlier
plotters, their workspaces and both arXiv source packages. The new
[plot](results/deff/comparison.png) uses these reconstructed numerical
results. The original source packages and workspaces stay outside this
repository. The original plotting and extrapolation code remains under
investigation in [OneWorld #7](https://github.com/uwarring82/things-to-consider-for-one-world/issues/7).

DFN granted the [response](notes/timestamps/2026-12-18-deff.tsr) to this
[request](notes/timestamps/2026-12-18-deff.tsq) at **2026-12-18 13:27:48 UTC**.
Use `python -I tools/verify_notes.py 2026-12-18-deff` to check the signature,
request, note and 12 linked file hashes offline as described above. The
private scanner rules were unavailable. The public scanner ran with
supplemental local patterns. Additional exact scanner entries cover the
public links, MATLAB workspace name, SciPy module and two timestamp objects.

### Population coordinate and systematic half-widths

OpenAI Codex prepared the [population note](notes/2026-12-18-population.md)
and [regression tests](numerics/test_fig4_population.py) for human review.
Revision `202e83c` contains the three analyses, [run records and new
diagnostic figure](results/population/). The Fig. 4 calculation uses the
printed July 17 endpoints. Its unrounded control calls the earlier dense
replay without modifying the solver. The article PDF, public sweep files
and restricted archive materials remain outside this repository.

DFN granted the [response](notes/timestamps/2026-12-18-population.tsr)
at **2026-12-18 14:42:24 UTC**. The [request](notes/timestamps/2026-12-18-population.tsq)
contains only the note imprint, nonce and protocol fields. The offline
command `python -I tools/verify_notes.py 2026-12-18-population` checks
the pinned root, signature, nonce, note and 13 manifest entries. The
scanner allowlist adds only the two exact timestamp paths and digests.
The public checks used supplemental local patterns because the original
private configuration was unavailable. The same limitations as in the
[DFN verification procedure](#dfn-timestamp) apply.

### Figure 4 scaling sensitivity and paired July sweeps

OpenAI Codex prepared the [scaling note](notes/2026-12-18-scaling.md)
and [tests](numerics/test_fig4_scaling.py) for human review. The analysis
and [derived results](results/scaling/) at `f3dcdd8` use the authors’
arXiv v2 PDF and the public July tables. The pooling diagnostics and
counterfactual horizontal shifts are new exploratory analyses. Each
extracted symbol is identified by its drawing index in the pinned PDF.
No raw experimental run or restricted notebook was added.

DFN granted the [response](notes/timestamps/2026-12-18-scaling.tsr) at
**2026-12-18 15:03:15 UTC**. The [request](notes/timestamps/2026-12-18-scaling.tsq)
contains a nonce, the SHA-256 imprint and protocol fields. Use
`python -I tools/verify_notes.py 2026-12-18-scaling` to verify the response,
nonce, note and 15 manifest entries offline. The scanner allowlist adds
only those two binary objects at their exact paths and digests. The public
scanner used supplemental local patterns because the original private
configuration was unavailable. The [timestamp limitations](#dfn-timestamp)
apply to this record too.

### Independent review of the Figure 4 population and scaling analyses

OpenAI Codex prepared the [computational review](notes/2026-12-18-review.md)
for human assessment. It covers #6 at `54de4f7` and #7 at `462cb53`.
Analysis revision `802976b` contains [the independent program](experiments/fig4_review.py),
[record](results/review/fig4.json), [plotter](experiments/fig4_review_plot.py)
and [diagnostic figure](results/review/fig4.png). The review shares the
original public inputs and supplies a separate extraction, population
calculation and regression. No restricted material or new measurements
were used.

DFN granted the [response](notes/timestamps/2026-12-18-review.tsr)
at **2026-12-18 15:21:34 UTC**. The [request](notes/timestamps/2026-12-18-review.tsq)
contains a nonce, a SHA-256 imprint and protocol fields. Run
`python -I tools/verify_notes.py 2026-12-18-review` for the offline
signature, request, note and 13 manifest checks. The [timestamp limits](#dfn-timestamp)
apply. The scanner allowlist adds only the two exact timestamp paths
and hashes. Supplemental local patterns were used with the public
scanner. The original private patterns were unavailable.

### One-ion observation windows

OpenAI Codex prepared this prospective numerical control for human
review. The [protocol](notes/2026-12-18-windows-plan.md) and
[settings](experiments/protocols/windows.json) were frozen on GitHub
at `76949b5` before the comparison. DFN issued the [protocol response](notes/timestamps/2026-12-18-windows-plan.tsr)
for its [request](notes/timestamps/2026-12-18-windows-plan.tsq)
at **2026-12-18 15:39:52 UTC**.

The [run](results/windows/run.json), [independent calculation](results/windows/check.json)
and [plot](results/windows/comparison.png) are at `2905142`. They
use the unchanged dense one-ion model and no measurement data.
The cross-detuning ordering in the [results note](notes/2026-12-18-windows.md)
was identified after computing the planned within-detuning contrasts.
DFN issued the [results response](notes/timestamps/2026-12-18-windows.tsr)
for its [request](notes/timestamps/2026-12-18-windows.tsq)
at **2026-12-18 15:45:29 UTC**.

Use `python -I tools/verify_notes.py 2026-12-18-windows-plan 2026-12-18-windows`.
The two manifests cover six and fourteen files respectively. The
[timestamp limitations](#dfn-timestamp) apply. The scanner allowlist
adds four binary objects by exact path and SHA-256. The public scanner
used supplemental local patterns because the original private patterns
were unavailable.

### Paired one-ion observation windows

OpenAI Codex prepared this comparison for human review. The previous
window study had established the first reversal and marginal block
summaries. The [paired protocol](notes/2026-12-18-paired-plan.md)
and [settings](experiments/protocols/paired.json) were frozen on GitHub
at `59fb6fe` before counting paired windows. DFN issued the
[plan response](notes/timestamps/2026-12-18-paired-plan.tsr) for the
[plan request](notes/timestamps/2026-12-18-paired-plan.tsq) at
**2026-12-18 15:51:48 UTC**.

The [paired record](results/paired/run.json), [exploratory follow-up](results/paired/followup.json)
and [plot](results/paired/comparison.png) are at `7a39ef9`. The
follow-up checks the three rare 48-period reversals identified in
the planned counts. The earlier solver and signed records are unchanged.
DFN issued the [results response](notes/timestamps/2026-12-18-paired.tsr)
for the [results request](notes/timestamps/2026-12-18-paired.tsq)
at **2026-12-18 15:57:22 UTC**.

Run `python -I tools/verify_notes.py 2026-12-18-paired-plan 2026-12-18-paired`
to check the two notes and their nine and twelve manifest entries.
[Timestamp limits](#dfn-timestamp) apply. The allowlist adds only the
four exact timestamp paths and hashes. The public scanner used
supplemental local patterns. The private configuration was unavailable.

### Spectral decomposition of paired one-ion windows

OpenAI Codex prepared this analysis for human review. The paired counts
were known. The [spectral protocol](notes/2026-12-18-spectral-plan.md)
and [settings](experiments/protocols/spectral.json) were frozen at
`60e6f6f` before ranking. DFN issued the [plan response](notes/timestamps/2026-12-18-spectral-plan.tsr)
for its [request](notes/timestamps/2026-12-18-spectral-plan.tsq)
at **2026-12-18 16:18:20 UTC**.

The [run](results/spectral/run.json), [independent quadrature check](results/spectral/check.json)
and [plot](results/spectral/comparison.png) are at `c6b5f41`. They
use the public one-ion model. The [results note](notes/2026-12-18-spectral.md)
separates the planned subtraction from the exploratory reconstruction
of the three exceptional windows. DFN issued the [results response](notes/timestamps/2026-12-18-spectral.tsr)
for its [request](notes/timestamps/2026-12-18-spectral.tsq)
at **2026-12-18 16:25:06 UTC**.

Run `python -I tools/verify_notes.py 2026-12-18-spectral-plan 2026-12-18-spectral`
to check both notes and their 13 and 14 manifest entries.
[Timestamp limits](#dfn-timestamp) apply. The scanner allowlist adds
only the four timestamp paths with exact hashes. Supplemental local
patterns were used with the public scanner. The original private
configuration was unavailable.

### Fixed three-beat predictions at four additional durations

OpenAI Codex prepared this test for human review. The previous
12- and 48-period spectral records and 3,072-period SDs were known.
DFN issued separate timestamps for the protocol, the numerical
predictions and the scored results.

| Note | Revision | UTC on 18 December 2026 | Request | Response | Files in manifest |
|---|---|---|---|---|---:|
| [Protocol](notes/2026-12-18-forecast-plan.md) | `0687759` | 16:52:41 | [TSQ](notes/timestamps/2026-12-18-forecast-plan.tsq) | [TSR](notes/timestamps/2026-12-18-forecast-plan.tsr) | 12 |
| [Numerical predictions](notes/2026-12-18-forecast-lock.md) | `6042523` | 16:54:23 | [TSQ](notes/timestamps/2026-12-18-forecast-lock.tsq) | [TSR](notes/timestamps/2026-12-18-forecast-lock.tsr) | 8 |
| [Results](notes/2026-12-18-forecast.md) | `653ef00` | 16:59:43 | [TSQ](notes/timestamps/2026-12-18-forecast.tsq) | [TSR](notes/timestamps/2026-12-18-forecast.tsr) | 18 |

Revision `54456c9` contains the [scores](results/forecast/scores.json),
[exploratory scan](results/forecast/miss.json), [plot](results/forecast/comparison.png)
and tests. Scoring reads the [stamped predictions](results/forecast/predictions.json)
at `6042523`. The start-time scan follows the scoring run. All
observations are from simulations. The original signed inputs remain
unchanged.

Run `python -I tools/verify_notes.py 2026-12-18-forecast-plan 2026-12-18-forecast-lock 2026-12-18-forecast`.
The [timestamp limits](#dfn-timestamp) apply. The scanner allowlist
adds the six exact timestamp paths and digests. The public scanner
used supplemental local patterns. The original private configuration
was unavailable.

### Whole-period and fractional starts at 60 and 72 periods

OpenAI Codex prepared this comparison for human review. The previous
integer counts and 60-period scan around start 120 were known. The
[protocol](notes/2026-12-18-phase-plan.md) and [settings](experiments/protocols/phase.json)
were fixed on GitHub at `2d7a7ec` before the full fractional-start
scan. DFN issued the [protocol response](notes/timestamps/2026-12-18-phase-plan.tsr)
for its [request](notes/timestamps/2026-12-18-phase-plan.tsq)
at **2026-12-18 17:08:20 UTC**.

The [full scan](results/phase/run.json), [exploratory offset bounds](results/phase/shifts.json)
and [plot](results/phase/comparison.png) are at `344695c`.
They use the existing one-ion model and no new experimental data.
DFN issued the [results response](notes/timestamps/2026-12-18-phase.tsr)
for the [request](notes/timestamps/2026-12-18-phase.tsq) covering the
[results note](notes/2026-12-18-phase.md) at **2026-12-18 17:16:09 UTC**.

Run `python -I tools/verify_notes.py 2026-12-18-phase-plan 2026-12-18-phase`
to verify both notes and their 14 manifest entries each. The
[timestamp limits](#dfn-timestamp) apply. The scanner allowlist adds
only four exact timestamp paths with SHA-256 digests. The public
scanner used supplemental local patterns. The original private
configuration was unavailable.

### Retrospective test of the three-beat reversal proxy

Starting from `1e99e54`, OpenAI Codex used the [frozen coefficients](results/forecast/predictions.json)
and [known phase intervals](results/phase/run.json) for the three common
settings at 60 and 72 periods. The [calculation](experiments/reversal.py),
[amplitude and curvature bounds](experiments/reversal_bound.py),
[independent grid replay](experiments/reversal_check.py), tests and
[results](results/reversal/) are at `e45efe6`. The two partial SD
substitutions are retrospective. The existing forecast remains unchanged.

DFN granted the [response](notes/timestamps/2026-12-18-reversal.tsr)
for the [request](notes/timestamps/2026-12-18-reversal.tsq) covering the
[lab note](notes/2026-12-18-reversal.md) at **2026-12-18 20:04:27 UTC**.
The note binds 18 file hashes. Verify with
`python -I tools/verify_notes.py 2026-12-18-reversal`. The
[timestamp limits](#dfn-timestamp) apply. The scanner allowlist adds
only the exact request and response paths with SHA-256 digests.
The public scanner used supplemental local patterns because the
original private configuration was unavailable.

### Residual variance at the seven 60-period peaks and one false alarm

Starting from `dae466a`, OpenAI Codex used the signed [reversal study](notes/2026-12-18-reversal.md)
to select eight starts at each of its three numerical settings. The
[decomposition](experiments/residual.py), [independent replay](experiments/residual_check.py),
[grid subtraction](experiments/residual_grid.py), [figure](results/residual/comparison.png)
and tests are at `86e0a32`. The additional products were selected after
inspection. The analysis is retrospective and preserves the earlier
predictions. All numerical inputs are in this repository.

DFN granted the [response](notes/timestamps/2026-12-18-residual.tsr)
for the [request](notes/timestamps/2026-12-18-residual.tsq) covering the
[lab note](notes/2026-12-18-residual.md) at **2026-12-18 20:32:51 UTC**.
The note binds 21 file hashes. Verify with
`python -I tools/verify_notes.py 2026-12-18-residual`. The
[timestamp limits](#dfn-timestamp) apply. The scanner allowlist adds
only the exact request and response paths with SHA-256 digests.
The public scanner used supplemental local patterns because the
original private configuration was unavailable.

### Frozen spectral prediction at both detunings

OpenAI Codex started from `c5c3a9e` and used the same noiseless one-ion
Hamiltonians. After inspecting the static line powers and envelopes,
we committed the [protocol](notes/2026-12-18-transfer-plan.md) and
[selected lines](results/transfer/selection.json) at `a13d9e7` before
predicting on [3073,6145). The [prediction record](notes/2026-12-18-transfer-lock.md)
at `cfb099d` binds [all forecasts](results/transfer/predictions.json)
before full propagation. The [scores](results/transfer/scores.json),
[plot](results/transfer/comparison.png), [audit](results/transfer/audit.json)
and scoring tests are at `7631572`. The 32-line primary model failed
the recall criterion. All inputs are in the repository.

| DFN record on 18 December 2026 | UTC | File hashes | Evidence |
|---|---|---:|---|
| Selection protocol | 20:41:07 | 18 | [Request](notes/timestamps/2026-12-18-transfer-plan.tsq) · [Response](notes/timestamps/2026-12-18-transfer-plan.tsr) |
| Predictions | 20:43:37 | 12 | [Request](notes/timestamps/2026-12-18-transfer-lock.tsq) · [Response](notes/timestamps/2026-12-18-transfer-lock.tsr) |
| [Results](notes/2026-12-18-transfer.md) | 20:51:06 | 29 | [Request](notes/timestamps/2026-12-18-transfer.tsq) · [Response](notes/timestamps/2026-12-18-transfer.tsr) |

Verify all three records with
`python -I tools/verify_notes.py 2026-12-18-transfer-plan 2026-12-18-transfer-lock 2026-12-18-transfer`.
The [timestamp limits](#dfn-timestamp) apply. Execution times are
self-reported. The scanner allowlist adds only the six exact timestamp
paths with SHA-256 digests. The public scanner used supplemental local
patterns because the original private configuration was unavailable.

## Local spin–mode explorer · 18 December 2026

OpenAI Codex prepared the [instrument](explorer/README.md) for human
review. Its [comparison curves](explorer/FIGURE.md) are digitized
numerical lines from the authors’ arXiv v2 Fig. 2(a), subject to the
publication's own rights. Independent simulations supply all state
diagnostics. The [laboratory note](notes/2026-12-18-network.md) records
the assumptions, validation and SHA-256 manifest. The model was added
on the `concept/spin-mode-network` branch, based directly on `d9a2e69`.
The historical solver and data have not changed.

DFN granted the [timestamp](notes/timestamps/2026-12-18-network.tsr) at
17:23:27 UTC. The [request](notes/timestamps/2026-12-18-network.tsq)
contains the note's SHA-256 digest and nonce. The timestamp establishes
existence of this digest by issuance. It does not certify the findings,
authorship or run time. Run `python -I tools/verify_notes.py 2026-12-18-network`
at this revision. The offline verifier comes from the same sandbox's
`study/three-beat-prediction` work at `ca9fbcb`. It checks the signature,
pinned DFN Community Root CA 2022 fingerprint, certificate validity at
issuance, request, note and bound file bytes. There is no live revocation
check. The scanner recognizes CSS and JavaScript as text, the documented
loopback address and these two RFC 3161 files by exact path and digest.

## Entanglement diagnostics · 18 December 2026

OpenAI Codex prepared the pairwise and joint logarithmic negativities,
formation bounds, parameter-dependent calculation, controls and tests
for human review. See the [laboratory note](notes/2026-12-18-entanglement.md)
for definitions, model restrictions and a SHA-256 manifest covering the
pinned Hamiltonian and explorer. DFN granted the [timestamp](notes/timestamps/2026-12-18-entanglement.tsr)
at 20:06:58 UTC for the [request](notes/timestamps/2026-12-18-entanglement.tsq).
The same verification limits apply. The scanner accepts these two
additional timestamp files by exact path and digest.

Run `python -I tools/verify_notes.py 2026-12-18-entanglement` at this
revision. For the earlier network manifest, check out `0364d79` in a
separate worktree and run its verification command there. The previous
note, timestamp, baseline preset files, digitized reference and historical
numerics are unchanged.

## 19 December 2026 · Explorer review and corrections

[Consolidated assessment](notes/2026-12-19-review.md) ·
[Correction record](notes/2026-12-19-explorer.md) ·
[DFN request](notes/timestamps/2026-12-19-explorer.tsq) ·
[Signed response](notes/timestamps/2026-12-19-explorer.tsr)

OpenAI Codex prepared the assessment from the supplied reviews, checked the
historical replay and made the interface, export and test changes. The ZIP
referenced by digest in the assessment was supplied for review and stays
outside the repository. The correction record binds the new checks and
the rebuilt offline file. Verify with
`python -I tools/verify_notes.py 2026-12-19-explorer` at this revision.
The two earlier notes verify at their original revisions. The scanner
allowlist includes GitHub source links, the Node setup action and the
exact timestamp digests. The original private patterns were unavailable.

## Public review site · 19 December 2026

`tools/build_pages.py` and `.github/workflows/pages.yml` were written by Claude
(Anthropic) at the author's request after the consolidation of PRs #2–#18 into
`main`. The workflow rebuilds `explorer/index.html` and refuses to publish if it
differs from the committed file, then renders every note under `notes/` to HTML
and deploys to GitHub Pages. Notes link to code and data at the exact commit the
site was built from. The rendering changes no note, manifest or timestamp file.

## Reading guide and site maintenance · 20 December 2026

OpenAI Codex prepared the [reading guide](notes/INDEX.md), README, site
and explorer presentation changes for human review. Research summaries
use the linked notes. The solver section cites separate Git snapshots
at `fdd68bb4abc2` and `ebf3b27fd5e5`. Those calculations remain outside
the main-branch benchmark. The short runtime examples on the README
were timed at `ea03359` on Linux x86-64, Python 3.12.16, NumPy 2.3.5,
SciPy 1.17.0, with one BLAS thread, including interpreter startup.

The [builder](tools/build_pages.py) uses the [Fig. 2 record](results/fig2_archive/2026-12-18.json)
and [replay functions](experiments/fig2_archive.py) to draw the archived
points, nominal solver and inferred finite calculation. The chart reports
the archived RMS values. The build rechecks the nominal RMS and all
201 replay samples. The dots are the archived numerical values. Both lines use the same time grid.
No measurements enter the plot. A full Git clone with NumPy, SciPy
and Python-Markdown is sufficient to build the site offline. Typesetting
equations in the browser uses MathJax from jsDelivr.

```sh
work=$(mktemp -d)
python -I tools/build_pages.py "$work/site"
python -I tools/check_pages.py "$work/site"
```

The [site check](tools/check_pages.py) runs in the existing explorer job.
The [interface](explorer/app.js) and its SVG export now label the simulated
network, ion count, active cutoff and reduced three-ion truncation.
[UI checks](explorer/check_ui.py) cover these labels. Solver code,
preset values, dated notes and receipts are unchanged. The earlier
explorer manifest includes the previous README and interface. Verify
it at [f7907ad](https://github.com/uwarring82/clos-prl-2016-sandbox/tree/f7907adad74d)
using the [worktree instructions](notes/INDEX.md#verification).

The scanner allowlist records the public Pages host, the existing
MathJax source and a public branch reference. Changed files were
checked with local supplemental patterns. The original private pattern
file was unavailable.

## Solver benchmarks beyond three ions · 19 December 2026

Claude (Anthropic) wrote the initial `bench/methods/` files (propagators, runs, report, cost
model, tests) and `notes/2026-12-19-methods.md` at the author's request, on
branch `bench/methods` from `ea03359`. The propagators use the pinned
projected displacement from `numerics/clos_ed.py`; the pinned solver and all
earlier notes are unchanged. The original top-level files in `bench/methods/results/` contain single
runs on a two-core cloud machine. The note carries no DFN timestamp.

## Purified MPS and spectator sampling · 19 December 2026

OpenAI Codex prepared the [independent analysis](notes/2026-12-19-mps.md)
for human review on `study/purified-mps` from PR #20 at `1b385f00dab8`.
Commit `2c476a079be4` corrects the spectator standard errors and spectral
bounds for negative detunings. The analysis and numerical records are
in `e16eb768e728`. The original simulations, their reported standard
errors, the earlier note and the pinned dense solver are preserved.
See the note for test conditions, timings and limits of inference.

DFN granted the [request](notes/timestamps/2026-12-19-mps.tsq) at
**2026-12-19 15:09:34 UTC**. The [signed receipt](notes/timestamps/2026-12-19-mps.tsr)
and the note can be checked with `python -I tools/verify_notes.py 2026-12-19-mps`
at the revision that introduced the note. The verification covers the
request nonce, note digest and all 42 file hashes. It establishes
existence by issuance. The two diagnostic times were selected post hoc.
The [verification limitations](#dfn-timestamp) apply.

A one-time, read-only Actions job submitted the fixed timestamp request.
The permanent workflow verifies the receipt offline and runs the solver
and audit tests. The scanner allowlist adds the two exact timestamp
paths and their digests, plus the author's existing Pages host in the
README. The changed files were screened using supplementary
local patterns because the private scanner configuration was unavailable.
New code is MIT. New text, figures and numerical results are CC BY 4.0.

## MPS convergence follow-up and archived review · 19 December 2026

Claude (Anthropic) ran `bench/methods/run_mps.py` unchanged from `e40ae08`
at caps 48 and 64 (one and two substeps) and cap 40 (two substeps), plus two
small-box settings, and wrote `bench/methods/mps_convergence.py` and
`notes/2026-12-19-mps-convergence.md` at the author's request. The folder
`review/2026-12-19-independent/` archives the independent review of
`concept/spin-mode-network` at `7309e8d`: the review text exported from
Claude Docs and the scripts and outputs behind it, with repository-relative
paths. No earlier note, record or timestamp changes.

### Convergence timestamp

OpenAI Codex checked all 68 manifest entries and reproduced the archived
`convergence.json` byte for byte from the saved runs. The [note](notes/2026-12-19-mps-convergence.md)
is unchanged from `11aa654d20bf`. Its statement about the absence of a DFN
request describes the initial commit.

DFN granted the [request](notes/timestamps/2026-12-19-mps-convergence.tsq)
at **2026-12-19 18:50:04 UTC**. The [signed receipt](notes/timestamps/2026-12-19-mps-convergence.tsr)
establishes the existence of the note digest by that time. The
[verification limits](#dfn-timestamp) apply. The following commands verify
the nonce, signature, note digest and 68 files at the receipt revision
from a checkout with full history.

```sh
set -eu
stem=2026-12-19-mps-convergence
rev=$(git log --diff-filter=A -1 --format=%H -- "notes/timestamps/$stem.tsr")
test -n "$rev"
dir=$(mktemp -d)
git worktree add --detach "$dir" "$rev"
python -I "$dir/tools/verify_notes.py" "$stem"
git worktree remove "$dir"
```

A one-time job sent only the fixed timestamp query. CI now verifies the
receipt offline and checks that the rendered note links to the revision
adding the receipt. The scanner records the exact request and response
digests and recognizes the note and timestamp paths as public filenames.
The scan used supplementary patterns because the original private file
was unavailable. The two existing matches on the MathJax script URL in
`tools/build_pages.py` were reviewed against the parent. The URL and
domain rules are unchanged.

## Plan for alternative spin-dynamics methods · 19 December 2026

Claude (Anthropic) wrote `notes/2026-12-19-spin-benchmark-plan.md` and
`bench/spin/mapping_check.py` at the author's request, on branch
`plan/spin-benchmarks` from `bcc02d3`. The check compares the pinned dense
solver with an independently built spin–boson form; no benchmark of the
proposed methods has been run.

### Spin benchmark protocol freeze

OpenAI Codex revised the draft at `fa10b22799c1` for the author's full
one-ion comparison and Julia choice. The [frozen protocol](notes/2026-12-19-spin-benchmark-plan.md)
at `5005cc0e958b` adopts the suggested ±0.700 MHz for one and two ions.
The archived ±0.500 MHz check remains unchanged. Only the module
docstring of the mapping script changed to distinguish bath parity from
the sign of detuning. The executable syntax tree was checked against
the draft. No candidate benchmark or new reference simulation was run
for this revision.

The protocol specifies a 0.003 accuracy target. The last MPS cap
increment informs investigation of the reference. It cannot raise
the accuracy target. The measured and retrospective residuals are
reported separately. The complete native time grids were checked
before the freeze. The nominal predictions at ±0.700 MHz remain to be
computed.

DFN granted the [request](notes/timestamps/2026-12-19-spin-benchmark-plan.tsq)
at **2026-12-19 19:11:05 UTC**. The [signed receipt](notes/timestamps/2026-12-19-spin-benchmark-plan.tsr)
establishes existence of the plan digest by issuance. It cannot certify
the order of execution elsewhere. The [verification limits](#dfn-timestamp)
apply. To verify the receipt, nonce, plan digest and all 19 input hashes,
use a checkout with full history.

```sh
set -eu
stem=2026-12-19-spin-benchmark-plan
rev=$(git log --diff-filter=A -1 --format=%H -- "notes/timestamps/$stem.tsr")
test -n "$rev"
dir=$(mktemp -d)
git worktree add --detach "$dir" "$rev"
python -I "$dir/tools/verify_notes.py" "$stem"
git worktree remove "$dir"
```

A one-time job sent the fixed timestamp query. CI checks the receipt
offline and verifies the link in the rendered plan. The scan allowlist
records the two timestamp digests, the plan and timestamp path stems,
and the two package documentation hosts. The original private patterns
were unavailable, so the scan used supplementary local patterns.

## One-ion method benchmarks · 19 December 2026

OpenAI Codex executed the [frozen protocol](notes/2026-12-19-spin-benchmark-plan.md)
on a shared cloud host and prepared the [stage-0 report](notes/2026-12-19-spin-one.md)
for human review. See the [reproduction guide](bench/spin/README.md).
The underlying records are in `8fcb7ead14c0` (NIBA and reference controls),
`4e595d9bfe12` (Julia tree and common scores) and `9b390df25a8f`
(OQuPy, partial records, resource stops and diagnostics). The method-specific
settings were written locally before each candidate evaluation. The
short-window OQuPy diagnostics and higher-memory retries followed the
initial resource stops. Only local compute was used for the numerical
results. Repository automation checks the records and the rendered links.

DFN granted the [request](notes/timestamps/2026-12-19-spin-one.tsq) at
**2026-12-19 19:49:05 UTC**. The [receipt](notes/timestamps/2026-12-19-spin-one.tsr)
and 91 hashes can be verified at the receipt revision using
`python -I tools/verify_notes.py 2026-12-19-spin-one`. Only the fixed query
was submitted. The [verification limits](#dfn-timestamp) apply.

The scanner reads Julia files as text. It recognizes package identifiers
and tree hashes only on matching metadata lines in two byte-pinned
Julia package files. The added exceptions also cover the public method
reference host, relative protocol path, a matrix product expression
and exact timestamp paths and digests. The changed files were screened
with supplementary patterns because the original private patterns were
unavailable. The original software dependencies retain their own licences.
New code is MIT. The new notes, plots and derived data use CC BY 4.0.

## MPS at cap 96 · 19 December 2026

OpenAI Codex ran the unchanged purified-MPS solver locally on a shared
cloud host for four and five ions at cap 96, and replayed the two
archived cap-64 conditions as a software and host control. The
[reference note](notes/2026-12-19-mps-96.md) covers the data and analysis
at `96f0dce0fbc5`. The two archived cap-64 trajectories remain unchanged.
DFN granted the [fixed query](notes/timestamps/2026-12-19-mps-96.tsq)
at **2026-12-19 20:38:38 UTC**. The
[receipt](notes/timestamps/2026-12-19-mps-96.tsr) and 20 file hashes can
be checked at the receipt revision with
`python -I tools/verify_notes.py 2026-12-19-mps-96`. The
[verification limits](#dfn-timestamp) apply. The screening used
supplementary local patterns and pinned the timestamp files by digest.
New code is MIT. Derived data, plots and notes use CC BY 4.0.

## Two- and three-ion Julia checks · 19 December 2026

OpenAI Codex prepared the [branching test](notes/2026-12-19-spin-multi.md)
and [audit](bench/spin/tree/audit_multi.py) for human review.
The two-ion sweep and three-ion ranks through 48 ran on the local
shared host. That host became unavailable during the last primary rank.
The authorized [restart](bench/spin/tree/resumption.md) used the same
solver and pinned environment at `e4e6106b3d72`.
A [paired replay](bench/spin/tree/replay3.md) at `7f3f5f8af4be`
checked the effect of replacing the host. The two GitHub Actions jobs
had read-only repository access. Their [archived digests](bench/spin/tree/hosted.json)
and the raw numerical records are permanent inputs to the audit.
The one-time benchmark steps have been removed from the current workflow.
The ordinary test jobs check the archived results without rerunning Julia.

The lab note covers the records at `3ac282ede117`. DFN granted the
[fixed request](notes/timestamps/2026-12-19-spin-multi.tsq) at
**2026-12-19 22:08:11 UTC**. The [receipt](notes/timestamps/2026-12-19-spin-multi.tsr)
and 108 hashes can be checked at the receipt revision with
`python -I tools/verify_notes.py 2026-12-19-spin-multi`.
The [verification limits](#dfn-timestamp) apply. The private screening
patterns from the original author were unavailable. Screening used
supplementary local patterns and literal exceptions for the public
trajectory paths, plus path and digest pins for the timestamp files.
New code is MIT. Derived data, figures and notes use CC BY 4.0.

## MPS at bond cap 96 · 19 December 2026

Claude (Anthropic) ran `bench/methods/run_mps.py` unchanged from `bcc02d3`
at cap 96 with two substeps for four and five ions, and wrote
`bench/methods/mps_cap96.py` and `notes/2026-12-19-mps-cap96.md` at the
author's request. No earlier note, record or timestamp changes.

### Cap-96 timestamp

OpenAI Codex verified the 19 SHA-256 entries in the [original note](notes/2026-12-19-mps-cap96.md)
at `030e3c2cb7ad` and reproduced `cap96.json` byte for byte from the saved runs.
The note remains byte-identical. Its statement about the absence of a DFN
request describes the initial revision.

A [one-time job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50537062134/job/155936242424)
with no repository permissions submitted the fixed [request](notes/timestamps/2026-12-19-mps-cap96.tsq).
DFN issued the [receipt](notes/timestamps/2026-12-19-mps-cap96.tsr) at
**2026-12-19 20:39:38 UTC**. The [verification limits](#dfn-timestamp) apply.
Use the [convergence verification commands](#convergence-timestamp) with
`stem=2026-12-19-mps-cap96` to check the nonce, signature, note and
manifest at the receipt revision. CI repeats this offline and checks the
rendered link. The scanner records the exact request and receipt hashes.
The private pattern file was unavailable, so the public scan used
supplementary local patterns.

The [trajectory audit design](bench/methods/phase_protocol.md) records
the diagnostics before analysis of the recovered columns or propagation
of the second five-ion ensemble. The archived gaps were already known.
The cap-96 receipt covers the original note and its manifest only.

## Whole-trajectory phase audit · 19 December 2026

OpenAI Codex recovered the original 80 phase trajectories from the
archived inputs, ran 16 new five-ion trajectories and analyzed them
under the [design](bench/methods/phase_protocol.md) at `077b0b046664`.
The [audit](notes/2026-12-19-phases.md) at `9887bf8587a9` describes
the numerical method, simulation limits, uncertainties, run environment
and replay commands. It qualifies the interpretation of the original
cap-96 note without modifying it. Code is MIT. Text, figure and
simulation records are CC BY 4.0.

### Trajectory audit timestamp

A [one-time job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50537762084/job/155938419077)
with no repository permissions submitted the fixed [request](notes/timestamps/2026-12-19-phases.tsq).
DFN issued the [receipt](notes/timestamps/2026-12-19-phases.tsr)
at **2026-12-19 20:46:40 UTC**. The [verification limits](#dfn-timestamp)
apply. Use the [convergence verification commands](#convergence-timestamp)
with `stem=2026-12-19-phases` to check the nonce, signature, note and
21 hashes at the receipt revision. The audit timestamp covers the
completed study. The design has a separate earlier Git revision.

CI verifies the receipt offline, checks the rendered verification link
and tests the archived sampling statistics without repeating the large
propagations. The scanner records the exact request and receipt hashes
and the public link to the frozen benchmark plan. The public scan used
supplementary local patterns because the original private configuration
was unavailable.

## Dense ED and purified MPS timings · 19 December 2026

OpenAI Codex prepared the [comparison and handoff](notes/2026-12-19-ed-mps.md)
for human review. The solver revision was `e40ae085d8c8`. The [single-run
records](bench/methods/results/ed_mps.jsonl) and the [replay
script](bench/methods/compare_ed_mps.py) are in `41057e792d9e`. Peak RSS
includes the Linux process. These are contemporary timings. The historical
MATLAB runtime remains unknown.

A one-time job sent a fixed [digest request](notes/timestamps/2026-12-19-ed-mps.tsq)
to DFN, which granted the [receipt](notes/timestamps/2026-12-19-ed-mps.tsr)
at **2026-12-19 18:44:55 UTC**. The permanent workflow verifies the
receipt offline at the revision introducing the note. Run
`python -I tools/verify_notes.py 2026-12-19-ed-mps` there to check the
nonce, note digest and 14 file hashes. The [verification limits](#dfn-timestamp)
apply. The scanner allowlist adds only these two timestamp paths with
their exact digests. The changed files were screened with supplementary
local patterns because the original private configuration was unavailable.
New code is MIT. New text and timing records are CC BY 4.0.

## Solver integration and pre-release · 20 December 2026

OpenAI Codex prepared the combined tree and documentation for human review at the maintainer’s request. It preserves the histories of `ebf3b27fd5e5`, `fdd68bb4abc2` and `65adb077c4e9` alongside the site work at `1110adac61c2`. The [amendment](bench/methods/CAP96.md) records the only two colliding result paths. The original signed notes, timestamp requests, replies and numerical outputs are unchanged. The two phase-study consumers now use the relocated copies. The new comparison script and test check the inputs and document the trace differences. The comparison itself is retrospective and has no separate DFN receipt.

All 402 entries in the nine incoming DFN manifests were verified in the trees that first added the receipts. They represent 288 distinct path and digest pairs over 286 paths. CI checks the solver records and receipt revisions. The site uses the receipt commit for verification and for links from stamped notes into the benchmark directory. The [handoff](HANDOFF.md) and [release notes](RELEASE.md) list outstanding limitations. The citation metadata omits the placeholder software DOI and retains the article DOI. Schema validation used cffconvert. The local publication scan used supplementary patterns because the maintainer’s private pattern file was unavailable.

## Finite-window protocol · 20 December 2026

OpenAI Codex prepared the [prospective protocol](notes/2026-12-20-fig4-time-plan.md), the dense ED kernel, the setting and scoring driver and two test modules in [experiments/fig4time](experiments/fig4time/) for human review. They use the integrated pre-release `099835436740`. Only synthetic tests and a synthetic dimension-4,802 resource check were run on the new implementation before the freeze. Previous work at these parameters is disclosed in the protocol. A single fixed SHA-256 query is submitted to DFN by a temporary read-only Actions job on the study branch with no repository checkout or credentials. Verify the note and its eight input hashes with `python -I tools/verify_notes.py 2026-12-20-fig4-time-plan` once the receipt is archived.

The protocol was committed at `c8f0eaf7b2b9`. DFN issued its receipt at 2026-12-20 12:49:58 UTC ([one-time job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50627340817/job/156218137519)). The pinned trust anchor, query, note and eight hashes verified locally before launching any study grid. The receipt commit removes the submission job and adds offline checks.

## Timing and scoring the Fig. 4(b) grid · 20 December 2026

OpenAI Codex executed the [frozen protocol](notes/2026-12-20-fig4-time-plan.md) on the receipt revision `65fb83a094a0` from 12:50:58 to 12:54:43 UTC, including scoring. Tier 1 was saved separately at `504fab73858c`. Both tiers used the same inputs. The [result note](notes/2026-12-20-fig4-time.md) records the findings for human review and hashes the 72 complete records, scores, plot, protocol and scripts. All settings were retained. No scoring rule changed. The analytic regression check, independent one-ion quadrature, leverage diagnostic and plot were added after scoring. The diagram is generated from the saved numerical evidence using Matplotlib. Code is MIT and new project text, plots and simulated data are CC BY 4.0.

The result was committed at `942b37e17026`. DFN issued its receipt at 2026-12-20 12:56:24 UTC ([one-time job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50627984322/job/156220133205)). Offline verification covers the query, note and 82 file digests. The archival commit removes the submission job, wires both verifications into CI and updates the overview, reading guide, site sources and handoff. The study is subsequent to the v0.1.0 pre-release.

## Four-ion cutoff protocol · 20 December 2026

At the maintainer’s request, OpenAI Codex prepared a [prospective return study](notes/2026-12-20-fig4-return-plan.md) on the Fig. 4(b) branch revision `cef230dad9da`. The [implementation and independent checks](experiments/fig4return/) are for human review. They reuse the projected exponential, published parameters and all nine earlier detunings. The protocol declares the cutoff sequence, both inverse purities, two-increment criterion, fixed-support diagnostic and return curves. Pre-freeze tests used no larger box than the earlier cutoff 6. A one-time Actions job with no repository checkout submits the fixed digest and nonce to DFN. Larger runs require a verified receipt. Code is MIT and new project text, figures and simulated data are CC BY 4.0.

The plan at `0c3b40fc342d` received its [DFN timestamp](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50629102367/job/156223609604) at 13:07:22 UTC on 20 December 2026. The receipt, query and 27 file hashes were verified locally before scheduling the larger boxes. The receipt commit runs a one-time read-only matrix for cutoff 8 on standard Linux runners. Each job verifies the same plan before computing, then returns its record with a SHA-256 digest. The cutoff-7 runs use the same code locally.

## Four-ion cutoff results · 20 December 2026

OpenAI Codex executed all 18 new diagonalizations at `a8160bc29344`, starting at 13:08:22 UTC after the protocol timestamp. The local cutoff-7 batch and [cutoff-8 hosted jobs](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50629200890) used different machines and thread counts. The nine hosted records were unpacked from job output, matched to the printed digests and checked against the fixed inputs. The launch job was removed from the branch. Commits `e3c1d87a004c`, `979d48692adc`, `861001fc3ee2` and `525053349ab0` preserve successive batches. The [study note](notes/2026-12-20-fig4-return.md) records the full-grid failures, controls and reproducibility limits. The figures, diagnostic summaries and [CSV](results/fig4return/dimensions.csv) were prepared after the protocol freeze. The original decision rule and all archived runs are unchanged. The supplementary local publication scan used the public rules and local patterns, without the maintainer’s private pattern file.

The result note at `911ccc0e9dc2` received its [DFN timestamp](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50630208371/job/156227060223) at 13:18:01 UTC. The query, note and 30 manifest entries verified offline. CI checks the two receipts, direct quadrature tests, saved records, scores and CSV. The archival commit removes the one-time receipt job and updates navigation, site sources and the handoff. No new DOI or change to the tagged pre-release is involved.

## Thermal spin forecasts · 20 December 2026

Following the maintainer’s post-hoc refit at `184132fb219c`, OpenAI Codex reproduced the old slopes, read the mixed-state bounds and prepared the [protocol](notes/2026-12-20-mix-plan.md), [two-stage ED and scoring scripts](experiments/fig4fresh/) and small-system tests for human review. The free exponents were learned from the earlier two- and three-ion records only. The new detuning grid, practical 5% margin, comparator models, secondary tests and small mixed-overlap benchmark are choices for this follow-up. Both stages ran locally, with no external data acquisition. One-time GitHub jobs submitted fixed digest requests to DFN.

- Protocol `d22b3ebed2e3` received its [DFN timestamp](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50645746258/job/156275824105) at 15:45:22 UTC. The query, note and 16 file hashes verified before the first calculation. The feature pass began at 15:46:04 on `477b6aadbd8f`. It evaluated both inverse purities without the spin readout.
- [Prediction lock](notes/2026-12-20-mix-lock.md) `9a9b068aa1c7` received its [DFN timestamp](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50646103738/job/156276952926) at 15:48:45 UTC. The query, note and 23 file hashes verified before starting the target pass at `76592a15904b`. This pass recomputes eigenpairs, both dimensions and the spin SD, saving raw sampled traces for all three support and dynamics choices.

The target pass ran from 15:49:13 to 15:52:12 UTC including scoring. The six-period mixed-overlap benchmark then ran at 15:52:22–26 UTC on the same revision. OpenAI Codex prepared the support brackets, plot, independent NumPy QR replay and [result note](notes/2026-12-20-mix-results.md). The component finite-time inequality and cap-16 support comparison are supplementary calculations. No four-ion propagation with this cap or five-ion evolution was performed. [The result receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50646713773/job/156278868827) for `594350d57218` was issued at 15:54:30 UTC. Verification covered the query, note and 33 file hashes. CI replays all three receipts, the stored scores, sampled SDs, support checks and the small matrix-free benchmark. The full fresh ED sweep remains manual.

The private scanner configuration was unavailable in this workspace. The local scan used the repository rules with supplemental environment patterns. The temporary receipt jobs contained the public DFN endpoint and a fixed RFC 3161 query, both reviewed explicitly. These jobs are removed on archiving each receipt. The scan allow-list adds the two exact run revisions and six timestamp file digests.

## Thermal preparation protocol · 20 December 2026

The maintainer proposed separating preparation and participation, three occupation scalings at fixed Hamiltonian, the five-ion interval 340–600 and independent random-phase overlaps. OpenAI Codex prepared a [prospective draft](notes/2026-12-20-prep-plan.md) on `38d347477190`, the [frozen forecast file](results/fig4prep/frozen.json), [fit, scoring and synthetic checks](experiments/fig4prep/) for human review. Choices added here include paired changes at the earlier detunings, the three-arm decision rule, the separate mode swap, a 12-period envelope and conditional averaging over the second phase vector. The freeze uses 56 archived high-box rows, 45 in the principal fit. The full thermal baseline, the raw box and the normalised box are distinguished.

The [DFN receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50649989499/job/156289137408) for `35020b25897b` was issued at 16:24:52 UTC. The query, note and ten hashes verified offline. The generator was replayed on Linux x86-64 with Python 3.12.16 and NumPy 2.3.5. CI checks the receipt, the prior-data reconstruction and synthetic scoring. The one-time receipt job has been removed. The local scan used the same supplementary patterns as the preceding study. No spin dynamics or evolved purities at changed occupations, stochastic trials or five-ion outcomes were evaluated for this draft. A separate numerical forecast lock after the purity pass is still required by the proposed design.

## Thermal preparation test · 20 December 2026

At the maintainer's request Claude (Anthropic) ran the frozen protocol from a cloud workspace and prepared the [driver, audit and independent replay](experiments/fig4prep/), the [lock](notes/2026-12-20-prep-lock.md) and the [result note](notes/2026-12-20-prep-results.md) for human review. The separation into preparation and gain, the three scale arms, the five-ion interval and the random-phase overlaps had been suggested in the same review conversation and relayed by the maintainer. The protocol, coefficients, forecasts and scorer are unchanged from `540bd5ed`.

The purity pass ran at `4ac6afab` from 16:33:43 to 16:34:52 UTC and built no spin quantity. The [lock receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50651198551/job/156292921979) for `8f72f23` was issued at 16:36:02 UTC. The query, note and 30 hashes verified offline before the readout pass at `0c870951`, 16:37:08 to 16:40:08 UTC. The [result receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50652270991/job/156296273980) for `b3582e3` was issued at 16:46:02 UTC and verified with 38 hashes. Both one-time receipt jobs have been removed. Python 3.13.18, NumPy 2.5.3 and SciPy 1.18.1 on Linux x86-64. The private scanner configuration was unavailable, so no scan was run on the 56 new files. No five-ion propagation, stochastic trial or one-ion preparation was evaluated.

## Five-ion SD amendment · 20 December 2026

OpenAI Codex reviewed the thermal study at `bdeefeff0cc7` and wrote a separate [amendment](notes/2026-12-20-prep-amend.md), [archived-trace check](experiments/fig4prep/five_check.py) and [plot](experiments/fig4prep/plot.py) for human review. The previous protocol, numerical forecasts, lock, scores and signed notes remain byte-identical. The amendment distinguishes the scale warning from five-ion traces at resonance from the seven untested detuned settings. No new five-ion dynamics were run. The [DFN receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50670359754/job/156352797477) for `3de35044f167` was issued at 19:34:52 UTC. Verification covered the query, note and 17 file hashes. The temporary receipt job was removed.

On Linux x86-64, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0, the preparation score and audit reproduced byte for byte. Both independent complex-solver comparisons passed the original tolerances. The archived results came from a different numerical environment. CI now compares regenerated preparation scores, audit and resonance checks with their saved records.

The original 56 additions and four modified files were scanned with the repository rules and supplementary environment patterns. All 40 initial findings were the same two public Git revisions in the feature and target metadata. Each was checked against its record and branch history before allowing those exact strings. No other findings remained on those paths. The original private patterns were unavailable. The fixed DFN endpoint and single public timestamp query in the temporary workflow were reviewed separately.

## Spin relaxation protocol · 20 December 2026

The maintainer identified a possible late decline in archived sub-windows and proposed testing purity coverage and spin relaxation together. On top of PR #26 revision `4ad82dd3f486`, OpenAI Codex prepared the [ED protocol](notes/2026-12-20-relax-plan.md), [pilot replay, driver, scorer and synthetic checks](experiments/relax/) and [joint measurement design](experiments/relax/coverage.md) for human review. Choices for this draft include five shared detunings, the interval through period 49, a stationary variance reference for locally centred windows, practical decision thresholds, and a separate persistence check. The stochastic design remains prospective and needs its own execution freeze.

The [DFN receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50673614830/job/156363044436) for `a9f9b1a32210` was issued at 20:06:37 UTC. The query, note and 22 file hashes verified locally. The temporary receipt job was removed. Local checks used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 on Linux x86-64. CI verifies the pilot replay, synthetic line and window tests and two toy phase-moment identities. No new ion dynamics or stochastic benchmark trials were evaluated. The private scanner configuration was unavailable, so local checks used supplementary patterns and a separate review of the fixed public timestamp query and endpoint.

## Spin relaxation study · 20–21 December 2026

At the maintainer's request Claude (Anthropic) ran the frozen [relaxation protocol](notes/2026-12-20-relax-plan.md) from a cloud workspace. The protocol, driver, scorer and reference are unchanged from `a1a6fbc`. Before any run Claude declared [two descriptive supplements](notes/2026-12-20-relax-amend.md), a stationary-scatter estimate and a cutoff-7 replay, with their [code](experiments/relax/supplement.py) and a pilot on two already-inspected settings. The sub-window comparison that motivated the protocol and the stationary check had been made in the same review conversation.

The [supplement receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50675810604/job/156369984659) was issued at 20:27:04 UTC on 20 December and verified with seven hashes. The frozen driver ran at `3a04d4e1` from 20:27:38 to approximately 20:33:21 UTC. The workspace then sat idle. The frozen score was computed and committed as `f469785e` at 05:21:12 UTC on 21 December. The supplements ran from 05:21:22 to approximately 05:45:18 UTC. Claude prepared the supplement table, [audit](experiments/relax/audit.py) and [result note](notes/2026-12-21-relax-results.md) for human review. The [result receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50738234704/job/156567247310) for `6e903e58` was issued at 05:50:18 UTC on 21 December and verified with 57 hashes. Both one-time receipt jobs have been removed. Python 3.13.18, NumPy 2.5.3 and SciPy 1.18.1 on Linux x86-64. The private scanner configuration was unavailable, so no scan was run on the new files. No stochastic trial and no five-ion propagation was evaluated.

## Relaxation record check

On 21 December 2026 OpenAI Codex checked [PR #27](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/27) at `90e909b6a776` and updated the reading guide, README, Pages sources and handoff for human review. The [study note](notes/2026-12-21-relax-results.md), [supplement plan](notes/2026-12-20-relax-amend.md), frozen code, receipts and all numerical records are unchanged. The following clarifications apply when reading them.

- **Timing.** The two end times quoted in the study note are the last job starts. Taking the maximum of `started_utc` plus `elapsed_s` in each batch gives 20:33:20.574 UTC on 20 December for the [grid](results/relax/runs/n3_857.json) and 05:45:18.339 UTC on 21 December for the [supplements](results/relax/cut7/n4_857.json). These are estimates of computation end from host clocks. The order of receipts, runs, score commit and supplements is unchanged. The records alone cannot establish when someone first inspected the outputs.
- **Precision.** The [stored audit](results/relax/audit.json) gives a maximum trace difference of 1.376 × 10⁻¹³ and an absolute relative difference in infinite-time SD of 1.393 × 10⁻⁸. The powers of ten in the note describe orders of magnitude. Both pass the [audit thresholds](experiments/relax/audit.py). The [cutoff-6 retained mass](results/relax/runs/n4_57.json) is 0.974785, correcting the plan’s 0.9751.
- **Interpretation.** Comparing the [primary rows](results/relax/score.json) with each detuning’s [late-time quantiles](results/relax/supplement.json) puts all five four-ion SDs inside their respective central 95% ranges at starts 33, 37, 41 and 45. The final rebound is compatible with late-time scatter. It does not show that relaxation was incomplete at period 49.

On Linux x86-64 with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0, all three relaxation receipts verified with 22, 7 and 57 hashes respectively. The score and supplement table replayed byte for byte. The independent rescore differed by at most 8.89 × 10⁻¹⁶ and the complex replay at +657 kHz by at most 1.31 × 10⁻¹³ in spin projection. CI now compares the rebuilt supplement table with the archive. The Pages plot reads the primary four-ion score and supplement quantiles directly. The mean view shows the five underlying series. Each individual view shows only that detuning’s late-time range.

The maintainer’s private scanner configuration was unavailable. The repository scan with supplementary workspace and identifier patterns initially flagged 45 occurrences of two public Git revisions in the 62 paths changed by the study. All 20 primary and 25 supplementary records were checked against the respective commits before allowing the two exact strings. The follow-up scan found no additional matches on the study and maintenance paths. The full scan still reports 33 findings in 20 older files unchanged from `0998354`, including workflow syntax, matrix products, public references, Matplotlib metadata and unsupported array and log formats. These files and their scan rules were left alone.

## Low-signal benchmark freeze · 21 December 2026

On PR #27 head `f791c71dab03` the maintainer proposed the archived five-ion variance replay, low-signal emphasis, four-ion ED targets, a two-ion control and shared box phases. OpenAI Codex prepared the [protocol](notes/2026-12-21-low-signal-plan.md), [driver and scoring code](experiments/low_signal/) and [pilot replay](results/low_signal/pilot.json) for human review. Choices added here include an exact zero-change control alongside the physical two-ion series, fixed SD 0.030 and zero-signal stress cases, equal allocation across detunings, trajectory jackknife intervals and separate positive-signal and boundary decisions. The phase trajectories at resonance were inspected in advance.

The [DFN receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50745580648/job/156590484898) for `96a504b905ad` was issued at 06:46:11 UTC. The query, note and 38 bound files verified offline. The temporary job sent only the fixed RFC 3161 query and has been removed. Prior to the freeze the local checks used archived records and deterministic fixtures, including an artificial four-level propagation. No prospective phase batches, new ion trajectories or five-ion coverage estimates were produced. CI repeats the receipt, pilot and deterministic tests. Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0 on Linux x86-64. The private scanner configuration was unavailable, so publication checks used the repository rules with supplementary local patterns and separate inspection of the public DFN request.

## Low-signal benchmark run · 21 December 2026

At the maintainer's request Claude (Anthropic) ran the frozen [low-signal protocol](notes/2026-12-21-low-signal-plan.md) from a cloud workspace at `edc6ac591b89` without changing the protocol, driver or scorers. The receipt, archive replay and ten deterministic tests were verified at 06:58 UTC. All 120 parts ran in two processes with one BLAS thread each, first start 06:58:51 UTC and computation end about 08:37:01 UTC from host clocks, 3.25 CPU-hours in total. No part was interrupted or retried and no partial result was scored. The frozen score was written after the last part and committed as `9c7b959` before the audit. Claude prepared the [audit](experiments/low_signal/audit.py) and [result note](notes/2026-12-21-low-signal-results.md) for human review. The [result receipt](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50762889996/job/156646406323) for `3c316a11` was issued at 08:44:50 UTC and verified with 129 hashes. The one-time receipt job has been removed. Python 3.13.18, NumPy 2.5.3 and SciPy 1.18.1 on Linux x86-64. The private scanner configuration was unavailable, so no scan was run on the new files. No five-ion propagation was evaluated.

## Low-signal record check

On 21 December 2026 OpenAI Codex checked [PR #28](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/28) at `37c90e5a53e5`. Both receipts and their 38 and 129 hashes verified. Replaying all 120 parts reproduced the full parsed score. The independent +657 kHz replay differed by at most 4.1 × 10⁻¹⁵ in absolute spin statistics and 2.3 × 10⁻¹⁴ in relative integrated Y on Linux x86-64, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. CI now compares the complete rebuilt score numerically with the archived score. The signed plan, study note, code and outcomes are unchanged.

The [additional count](experiments/low_signal/check_windows.py) is retrospective. At zero signal in the final window, ten of the 1,000 signed intervals lie wholly below zero and 990 include it. A wholly negative interval supplies no physical upper endpoint. The observation of zero positive lower endpoints applies to this window. Across starts 21, 33, 37, 41 and 45, seven batches have a positive lower endpoint somewhere. These correlated checks cannot guarantee zero false signals.

At start 45 the average plug-in minus cross-draw variance is 0.00020462, equivalent to SD 0.01430. In the paired change against start 9 the residual is −0.00003083. Cancellation is partial. Holding the noise process fixed, the expected plug-in excess scales as 1/m with draw count m. The projected 64-draw equivalent SD of 0.00715 is neither a resolution threshold nor a five-ion observation.

The private scanner configuration was unavailable. The scan used repository rules and supplementary local patterns. Four matches on the 130 original PR paths were references to the public plan, results and timestamp paths. The allow-list records those exact strings.

## Five-ion protocol freeze · 21 December 2026

On the reviewed PR #28 branch at `e41d780`, the maintainer proposed the signed interval rules and 64 draws for the weak-signal regime. OpenAI Codex prepared the [prospective protocol](notes/2026-12-21-five-plan.md), [propagator, scorer, checkpoint driver and tests](experiments/five_ions/) and [operation budget](results/five_ions/budget.json) for human review. The seven settings and conditional predictions come from the earlier forecast. Choices here include requiring both paired contrasts for the joint statement, a separate conservative upper bound for SD, 16 matched controls per box and an intermediate calculation that holds preparation fixed while enlarging the dynamics box.

The [one-use DFN job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50766783043/job/156659363447) on `d7087db4d5a1` submitted only the fixed RFC 3161 query. The receipt issued at 09:09:10 UTC verified offline against the query, note and 28 hashes. The temporary job has been removed. The software checks used Linux x86-64, Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. All 16 deterministic tests passed. A separate rehearsal combined 84 fabricated parts, and the step counts matched all 21 cases with a dummy matrix action. No prospective trajectories were sampled. CI checks the receipt, deterministic fixtures and budget. The private scanner configuration was unavailable. The scan used repository rules and supplementary local patterns.
