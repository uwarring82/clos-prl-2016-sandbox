# Spin dynamics in trapped ions · Clos et al. (2016)

[Research site](https://uwarring82.github.io/clos-prl-2016-sandbox/) · [Spin–mode explorer](https://uwarring82.github.io/clos-prl-2016-sandbox/explorer/) · [Reading guide](notes/INDEX.md) · [Provenance](PROVENANCE.md) · [Issues](https://github.com/uwarring82/clos-prl-2016-sandbox/issues)

Which calculations produced the published curves, and how much can a finite spin trace tell us about thermalisation? This open lab notebook revisits [Clos, Porras, Warring and Schaetz, *Phys. Rev. Lett.* **117**, 170401 (2016)](https://doi.org/10.1103/PhysRevLett.117.170401). The sandbox studies have **not been peer reviewed**. We compare solvers with dense exact diagonalisation (ED), replays with archived numerics and figure paths with the [authors’ arXiv v2 manuscript](https://arxiv.org/abs/1509.07712v2). These comparisons alone cannot establish agreement with experimental populations.

## Start here

| Goal | Start with | First run |
|---|---|---|
| Inspect a spin revival | [Explorer](https://uwarring82.github.io/clos-prl-2016-sandbox/explorer/) → **2 ions** → **Compare revival** · [Guide](explorer/README.md) | Browser, no install |
| Trace Figs. 2 and 3 | [Fig. 2 archive](notes/2026-12-18-fig2-archive.md) · [Fig. 3 tables and paths](notes/2026-12-18-fig3.md) | [Fig. 2](experiments/fig2_archive.py) and [Fig. 3](experiments/fig3_provenance.py) one-ion scripts, <1 s each |
| Reconstruct Fig. 4 | [Effective dimension](notes/2026-12-18-deff.md) · [Scaling review](notes/2026-12-18-review.md) | [Zero-detuning check](experiments/deff_history.py), <1 s |
| Test what changes after period 13 | [Four-ion relaxation](notes/2026-12-21-relax-results.md) · [Windows and predictions](notes/INDEX.md#observation-windows) | [Rescore 20 stored runs](experiments/relax/score.py) ~1 s · [One-ion scan](experiments/windows.py) ~11 s |
| Benchmark a solver | [Dense and matrix-free results](bench/results.md) · [MPS and tree studies](notes/INDEX.md#solver-studies) | [One-ion benchmark](bench/harness.py) below, ~3.5 s |

Times are indicative wall times for the small commands below on Linux x86-64, Python 3.12, one BLAS thread. The full figure and many-ion studies take longer and may require external inputs.

## What happens after period 13?

In the [four-ion simulation](notes/2026-12-21-relax-results.md), spin fluctuations fell at **all five detunings** between periods 9–13 and 21–25. The local spin standard deviation (SD) fell from **2.26 to 1.45 times** the stationary scale for a four-period window, taking the geometric mean across detunings. Only four ions met both [prespecified criteria](notes/2026-12-20-relax-plan.md) for continued and sustained decline.

In the [late-time comparison](notes/INDEX.md#spin-relaxation), periods 33–37 are the first sampled window where all five SDs lie inside their respective central 95% ranges. They remain inside through the final rebound at 45–49. The calculation leaves the equilibration time open. The archived five-ion spin traces stop at period 13.

**Can 16 random-phase draws resolve a weak signal?** In the [four-ion calibration](notes/2026-12-21-low-signal-results.md), 94.6% of intervals contained the true variance at an imposed SD of 0.030 over periods 45–49. Only 84.4% excluded zero on the positive side. The positive-signal criteria passed. The [zero-signal check](notes/INDEX.md#low-signal-calibration) missed the 93–97% coverage target at 99.0%. Five-ion spin coverage is unknown.

**Frozen, awaiting execution.** The [five-ion protocol](notes/2026-12-21-five-plan.md) compares spin variances over periods 21–25 and 45–49 with 9–13 at seven detunings. The same 64 trajectories per detuning supply the 12-period mixed purity. [Execution guide and estimated cost](HANDOFF.md#five-ion-execution).

## What the evidence supports

| Status | Finding | Limit |
|---|---|---|
| **Retrospective replay** · [Fig. 2](notes/2026-12-18-fig2-archive.md) | The nominal solver gives RMS 0.09466 against the 201 numerical samples. With inferred parameters and levels 0–10, a finite oscillator gives 3.90 × 10⁻¹⁴. | The filename and Table II indicate cutoff 20. The [publication run](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/1) remains unidentified. |
| **Source reconstruction** · [Fig. 3](notes/2026-12-18-fig3.md) | All 111 archived rows match with cutoff 6 and the transient included. Different settings recover 214 of 216 solid-curve pairs. All 103 dashed knots trace to a separate summary. | The last two four-ion pairs and the final APS paths remain open. |
| **Numerical reconstruction** · [Fig. 4](notes/2026-12-18-deff.md) | The historical fourth-order displacement gives 2.85726 at one ion and zero detuning. The finite exponential gives 2.90069. | The [population coordinate](notes/2026-12-18-population.md) is inferred. The original fitting code is missing. |
| **Descriptive fit** · [Fig. 4(b)](notes/2026-12-18-review.md) | For 51 symbols with effective dimension ≤25, the pooled exponent is 0.533. With separate intercepts per ion count it falls to 0.208. | All symbols above 25 come from five ions. The pooled slope alone cannot determine a scaling law at fixed ion count. |
| **Prospective simulation** · [Fig. 4(b) windows](notes/2026-12-20-fig4-time.md) | Across 27 one- to three-ion settings the within-count exponent changes by +0.06231 from infinite time to periods 1–13. Neither matched dimension beats all controls. | Nine short windows miss the cadence check. All nine four-ion settings miss the dimension cutoff criteria. The five-ion region is open. |
| **Cutoff test** · [Four-ion returns](notes/2026-12-20-fig4-return.md) | At 12 periods, five of nine component dimensions pass the 7→8 change. For the mixture, changing the initial ensemble contributes +1.256 to +1.259 percentage points. | Neither definition meets the 0.5% criterion for both 6→7 and 7→8 at 12 periods. [All 72 comparisons](results/fig4return/dimensions.csv). |
| **Held-out prediction** · [Which dimension?](notes/2026-12-20-mix-results.md) | At 20 fresh two- and three-ion detunings, mixed dimension lowered log-SD error versus component by 50.8% at infinity and 32.4% at 12 periods. | [Detuning interpolation](results/fig4fresh/forecasts.png) did better. The fresh infinite-time mixed exponent was 1.09 within counts and 0.62 pooled. |
| **Prediction missed** · [Changing preparation](notes/2026-12-20-prep-results.md) | Across 30 matched pairs the two-factor model lost to the fitted preparation baseline at both horizons. The [arm means](results/fig4prep/transfer.png) were near 0.60 at infinity and 0.40–0.54 at 12 periods. | [Five-ion amendment](notes/2026-12-20-prep-amend.md) · The 12-period SD estimate of 0.06282 is retired. The gain ranges remain untested. |
| **Prespecified criteria missed** · [One ion](notes/2026-12-18-transfer.md) and [two ions](notes/2026-12-19-spin-result.md) | A 32-line model found all five reversal intervals but recalled 89.01% of positive starts against a 90% target. Early information reduced two-ion mean absolute error by 0.000312 against 0.002 required. | The first test used overlapping windows on a later segment of one noiseless trajectory. The second used 16 held-out simulations. |

**Explorer limits.** In the [two-ion comparison](notes/2026-12-18-entanglement.md), mode 2 leads in mutual information and mode 1 in logarithmic negativity. All links and currents come from the simulated joint state in the bare spin–Fock basis. The dashed curve comes from [numerical artwork](explorer/FIGURE.md). **Three ions at cutoff 6 are qualitative**, especially for weak links and currents. [Download the standalone HTML](explorer/index.html) with GitHub’s download button to work offline.

**Solver studies under review.** The [three-ion tree](notes/2026-12-19-spin-multi.md) meets the ED target at resonance but misses the rank and time-step criteria. At four and five ions the [two cap-96 runs](bench/methods/CAP96.md) differ by at most 0.000088 and 0.000170 respectively. Each comparison is one pair. Both 64→96 increments still exceed 0.001. At 6.7 periods [fresh phases](notes/2026-12-19-phases.md) reduce the five-ion gap from +0.03843 to +0.01349. Shared bias remains possible.

## Replay locally

From the repository root, use a Python 3.12 or 3.13 environment with NumPy and SciPy. Install Matplotlib and pytest for the suite. Offline timestamp verification uses OpenSSL 3. The commands below need no Freiburg login.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tools/verify_pin.py
python -I tools/verify_fig2_note.py
python -I tools/verify_notes.py 2026-12-18-fig3 2026-12-18-deff
python -I experiments/fig2_archive.py
python -I experiments/fig3_provenance.py
python -I experiments/deff_history.py
(cd numerics && python -m pytest -q)
```

These three scripts print one-ion JSON records. [Full Fig. 3 instructions](notes/2026-12-18-fig3.md#reproduce-the-checks) identify the manuscript and historical checkout. For a small benchmark and follow-up checks, write fresh outputs outside the archive.

```sh
work=$(mktemp -d)
python -I bench/harness.py --N 1 --nc 6 --methods mf_exact \
  --out-json "$work/bench.jsonl" --out-md "$work/bench.md"
cat "$work/bench.md"
python -I experiments/windows.py > "$work/windows.json"
python -I experiments/test_spin_prediction.py
python -I experiments/fig4time/verify_fig4.py
python -I experiments/fig4return/verify_return.py
python -I experiments/fig4fresh/audit.py verify
python -I experiments/fig4fresh/verify_mixed.py results/fig4fresh/mixed.json
python -I experiments/fig4prep/audit.py > "$work/preparation.json"
python -I experiments/fig4prep/five_check.py
python -I tools/verify_notes.py 2026-12-20-relax-plan 2026-12-20-relax-amend 2026-12-21-relax-results
python -I experiments/relax/score.py results/relax/runs > "$work/relax.json"
cmp "$work/relax.json" results/relax/score.json
python -I experiments/low_signal/check_windows.py
```

## Verification and publication

[Pre-release scope](RELEASE.md) · [Current handoff](HANDOFF.md)

- **On push and pull request**, [tests](.github/workflows/tests.yml) check the imported files, run the numerics suite, rebuild the standalone explorer, test both solvers, check the research site and exercise Firefox. [Spin prediction evidence](.github/workflows/spin-prediction.yml) reconstructs all 240 forecasts and their scores from saved records. Together these jobs check 55 DFN receipts, including earlier explorer and solver revisions, and compare the two cap-96 pairs.
- **Study replays in CI** cover the [matrix-free overlap and scores](notes/2026-12-20-mix-results.md), [preparation scores, cutoff checks and resonance traces](notes/2026-12-20-prep-amend.md) and [relaxation scores and supplement table](HANDOFF.md#spin-relaxation). The relaxation audit also rebuilds one four-ion setting with the complex solver. The [low-signal checks](HANDOFF.md#low-signal-calibration) replay 120 parts, compare the complete score, count signed intervals and regenerate one four-ion batch. CI verifies the five-ion receipt and budget and runs synthetic tests only for that study.
- **On pushes to main or manual dispatch**, [Pages](.github/workflows/pages.yml) independently checks the explorer build and publishes the [site](https://uwarring82.github.io/clos-prl-2016-sandbox/). Each note links to source and, where available, its verification revision. [Actions history](https://github.com/uwarring82/clos-prl-2016-sandbox/actions).
- **Manual work** includes external PDF and legacy comparisons, full trajectory generation and larger solver sweeps. A [DFN timestamp](PROVENANCE.md#dfn-timestamp) establishes that a digest existed by issuance. It cannot certify the physics or historical attribution.

## Source and reuse

[Original numerics](numerics/) · [Replay scripts](experiments/) · [Run records](results/) · [Benchmark](bench/) · [Research questions](notes/INDEX.md) · [AI assistance and file history](PROVENANCE.md)

The Freiburg GitLab project `clos-prl-2016` requires sign-in. The [16-file manifest](tools/numerics.sha256) checks the public import. See [access and comparison instructions](PROVENANCE.md#verify-the-public-numerics) for the upstream revision `6ff363c`. The [reference files](numerics/params/ref/) include one measured Fig. 2 trace, one archived numerical trace and three earlier numerical sweeps. The raw measurement archive and measured Fig. 3 files are absent.

Cite [the paper](CITATION.cff) for the underlying work and identify the note and revision when citing a sandbox calculation. [MIT](LICENSE) covers code and [CC BY 4.0](LICENSE-text) covers project text and figures. For the anchor data the author offers CC BY 4.0 subject to [confirmation where rights holders differ](PROVENANCE.md). The publication retains its own terms.
