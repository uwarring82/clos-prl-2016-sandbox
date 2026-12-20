# Two supplements to the relaxation study, declared before the run

20 December 2026 · Claude (Anthropic) for human review · [Frozen protocol](2026-12-20-relax-plan.md) · [Supplement code](../experiments/relax/supplement.py) · [Pilot record](../results/relax/null_pilot.json)

**Nothing in the frozen protocol changes.** The grid, driver, scorer, windows, reference and four decision rules stand as stamped at 20:06:37 UTC. This note adds two descriptive supplements and fixes their definitions before any setting of the prospective grid is evaluated. Neither can replace or alter the primary verdict.

## Why

The decision compares single four-period windows with an RMS reference. A stationary trace still varies from window to window. On the two settings already inspected in the pilot, the supplement code gives the following at late times.

| Pilot setting | Stationary R, central 95% | Pairs 12 periods apart with ratio ≤ 0.9 | R at starts 1, 5, 9 |
|---|---|---:|---|
| 4 ions, resonance, cutoff 6 | 0.47–1.52 | 38% | 3.79, 2.58, 2.28 |
| 3 ions, +63 kHz, cutoff 12 | 0.56–1.45 | 36% | 2.01, 1.57, 1.11 |

R here divides by the RMS of the sampled windows. Drawing five independent stationary pairs from the four-ion distribution meets rule 1 in 2.3% of draws, rules 2 and 3 in 18% and rules 1 to 3 together in 1.5%. The three-ion values are 1.0%, 11% and 0.8%. Rule 1 carries most of the protection. Real detunings share a Hamiltonian family and are not independent draws, so these are rough guides and no error rate is claimed. An earlier unarchived pass with another seed and 150 pairs gave 0.47–1.50 and about 1%.

The second gap is the box. Through period 13 the cutoff-6 four-ion trace agrees with the larger MPS box within 1% in normalised local SD. The protocol's low and bridge boxes test 5 against 6. Nothing yet tests cutoff 6 out to period 49.

## Supplement 1 · Stationary scatter at every setting

For each of the 20 settings, in the high box with the original weights:

- Draw 200 start times uniformly between 10³ and 10⁵ drive periods with `numpy.random.default_rng([20261220, N, cutoff, kHz])`. Pair each start a with a + 12.
- Evaluate the spin on [a, a + 4] at 20 intervals per period, 81 samples, divisor 80, for all 400 windows.
- Record the 2.5, 16, 50, 84 and 97.5% quantiles of the local SD, the spread of its logarithm, the RMS, and the quantiles of the paired ratio.

Then report, for each scored window of the frozen study:

- whether its SD lies above the 97.5% or below the 2.5% stationary quantile of its own setting,
- the fraction of stationary windows at least as large,
- the fraction of stationary pairs with a ratio at most the observed s(21–25)/s(9–13),
- the sampled RMS over the frozen reference √V*, as a check of that reference.

Summarise at four ions by the number of detunings with s(9–13) above its 97.5% quantile and the number with s(21–25) inside the central 95%. These counts are descriptive. Windows overlap in spectrum and the quantiles carry sampling error from 400 windows.

## Supplement 2 · Four ions at cutoff 7

Diagonalise the five four-ion settings at cutoff 7, dimension 8,192. Apply the frozen `run.evaluate` to two supports: the cutoff-6 support embedded in the cutoff-7 Hamiltonian, and the full cutoff-7 support. Score both with the frozen `score.reduce_box` and `score.assess` at rate 20 and the central tolerance.

- Embedded against the frozen high box changes the dynamics at fixed support. Full against embedded adds thermal support, raising retained mass from 0.9751 to 0.9875.
- Report the change in every local SD and in the reference, all four rule quantities and both labels.
- If either cutoff-7 verdict differs from the primary, flag the primary as box-sensitive. The primary verdict itself stays as scored at cutoff 6.

## Order and execution

1. Verify both receipts.
2. Run the frozen driver for all 20 settings into `results/relax/runs`, one BLAS thread per worker, two workers.
3. Run the frozen scorer and save its output before either supplement.
4. Run both supplements sequentially with two BLAS threads, then `supplement.py table results/relax`.

Technical failures are retried at identical physics and disclosed. The supplements use the same Table III inputs, projected displacement and real ED convention as the protocol. The stochastic benchmark and the five-ion extension are untouched.

```sh
python -I tools/verify_notes.py 2026-12-20-relax-plan 2026-12-20-relax-amend
python -I experiments/relax/test_supplement.py
python -I experiments/relax/supplement.py pilot > pilot.json   # two inspected settings only
```

## Bound files

```sha256
a874d85d64305a618714739f795d076563f481feb8710fbc1bac828dd9cd6a66  notes/2026-12-20-relax-plan.md
3b4f39d56efe5414665cf9568507c74acc4f7393240d31ce46184815ffddcaea  experiments/relax/run.py
f2dc7430d7e9f91d2cf3d450f40cd5862e54edf47d623e5aa092dc5c835a0a35  experiments/relax/score.py
17b30536ea0e058c10bfc19eb71b188e59d829a41947ec5c1519d7c5ea64a664  experiments/relax/reference.py
08bc70fc7ccf690cde232269849ad02f4b3dfd070427dea96a8c3741bc081896  experiments/relax/supplement.py
8cce89cfdd4514d5ef652e55875dad26735e73a3479b82797de425897f1f1836  experiments/relax/test_supplement.py
1fb074f43368b715c81a6c9f727b8c051d64bba8b2f8190ebb262718098095a3  results/relax/null_pilot.json
```
