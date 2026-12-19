# Provenance
- `numerics/`, `tools/scan.py`, `tools/scan_allow.json`, `LICENSE`, `CITATION.cff`: pinned copy (git archive) of the author's
  reproduction code, source repository commit 6ff363c (2026-12-18, "Local build: ED code, tests, run records, scan, comparison page generator").
  The source project is on the University of Freiburg GitLab (sign-in required). Not a submodule. Changes after the pin are listed below.
- Tests at the pin: `cd numerics && python -I -m pytest -q` gives 11 passed, 3 subtests (numpy 2.x, scipy 1.1x, Python 3.13, macOS arm64).
- The numerical tests are regression pins, not agreement with the paper.
- AI assistance: notes and new scripts are drafted with AI help (Claude Sonnet 5.5 from Anthropic, and a university-hosted GPT-class chat model; Codex where stated per file) and reviewed by the author.
## Origin of the reference files (numerics/params/ref/)
- 1ion_wz0_exp.dat: measured Fig. 2 trace (N=1, wz=0; columns time [unit inferred], sigma_z, error), the experimental data behind the published figure [source: group measurement data, copied into the source code project at the pin].
- 1ion_wz0_num_nc20.dat and old_{1,2,3}ion_nums.txt: the group's 2015/16 numerics (Fock cutoff nc=20 for the Fig. 2 trace) used as comparison references by the source project. Not output of the new ED code in this repository.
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
