# Single-mode NIBA fails the accuracy test despite numerical convergence

19 December 2026 · OpenAI Codex · Stage 0 of candidate C · For human review

**Stop at one ion.** At +0.700 MHz the approximation yields $z=-1.715$ at 7.7 bare periods and violates $|z|\le1$ on 26 of 131 samples. No clipping was applied. All three nominal cases fail the 0.003 threshold, including zero detuning. The largest numerical refinement change in the final checks is below 0.000041.

## Nominal spin trace

The [pre-run settings](protocol.md) specify the up-surface thermal preparation, the sign convention and the quadrature. The [reference](../reference/stage0.json) uses projected dense ED at cutoff 22. Its change at cutoff 60 is below $1.23\times10^{-7}$ on the three common grids.

| Detuning (MHz) | RMS | Maximum absolute error | Period of maximum | NIBA there | ED there |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.52621 | 1.18428 | 11.0 | −0.52368 | 0.66060 |
| +0.700 | 0.83061 | 1.95595 | 2.0 | −1.21291 | 0.74303 |
| −0.700 | 0.32145 | 0.77717 | 7.7 | −0.18348 | 0.59369 |

The first sample outside tolerance occurs at 0.4 periods for zero detuning and 0.3 periods for either sign. NIBA discards correlations between distinct blips. A single undamped mode retains memory throughout these runs. This result concerns this approximation at the tested parameters.

## Independent checks

- The forward and reverse kernels agree with a direct thermal sum over 60 oscillator states to within $10^{-12}$ after dividing by $(2\pi)^2$. Uncoupled detuned Rabi oscillations agree within $10^{-5}$ through three periods. No convention change was indicated.
- The [refinement record](records/summary.json) compares 500, 1000 and 2000 steps per period at four Gauss nodes. Halving the final step changes the common traces by at most $3.41\times10^{-5}$, the archive by $4.08\times10^{-5}$ and the measured-time grid by $3.87\times10^{-5}$. These comparisons include bracketing interpolation. Increasing quadrature from two to four nodes at 2000 steps per period changes all samples by less than $6.2\times10^{-13}$.
- **Post hoc diagnostic.** To check the unphysical minimum independently, [the tests](test_niba.py) express the forward and reverse kernels as 119 harmonics using 60 Fock states. For each harmonic, two auxiliary variables integrate the sine and cosine convolutions. A 240-dimensional matrix exponential advances these variables together with $z$ and a constant source. This second solution of the same approximate equation reproduces the minimum and agrees within $1.14\times10^{-5}$ over all three traces. It does not validate the approximation against the physical model.

## Historical and measured data

These zero-detuning differences are descriptive. No fit or time shift was used. The single pre-zero measurement is outside the forward evolution.

| Series | Count | RMS | Maximum absolute error | Period of maximum |
|---|---:|---:|---:|---:|
| Archived numerics | 201 | 0.48629 | 1.04441 | 11.0985 |
| Archive, 0 to 13 periods | 177 | 0.49750 | 1.04441 | 11.0985 |
| Forward measurements | 99 | 0.49862 | 1.06743 | 8.82588 |
| Measurements, 0 to 13 periods | 89 | 0.50590 | 1.06743 | 8.82588 |
| Measurements, 1 to 13 periods | 82 | 0.52623 | 1.06743 | 8.82588 |

## Replay

From the repository root on Linux, choose a new output directory. The [finest run](records/n2000_q4.json) used one BLAS thread on an AMD EPYC 9V74, Python 3.12.16 and NumPy 2.3.5. All three traces together took 0.427 s and the process peaked at 31.7 MiB. The timer includes quadrature, evolution and sampling. It excludes imports, reference loading and data export. Other simulations shared this host.

```sh
python -I bench/spin/niba/test_niba.py
python -I bench/spin/niba/run.py replay-niba
```

Compare the resulting trace to [trace.json](trace.json). The original run files and summary are under [records](records/). Each record identifies its inputs by SHA-256, including the reference grids and the solver. The output contains 131 common samples per sign plus 201 archive and 99 forward measurement predictions.
