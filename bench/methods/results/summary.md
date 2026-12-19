# Benchmark summary (generated)

## One to three ions against dense ED

| Ions | Cutoff | Dimension | Dense ED (s) | Chebyshev, exact ensemble: max error / time (s) | Typicality R = 4 / 16 / 64: RMS error |
|---:|---:|---:|---:|---|---|
| 1 | 20 | 42 | 0.01 | 7.2e-12 / 0.2 | 0.074 / 0.046 / 0.037 |
| 2 | 10 | 242 | 0.12 | 4.0e-12 / 2.7 | 0.069 / 0.039 / 0.032 |
| 3 | 6 | 686 | 0.40 | 2.4e-12 / 19.1 | 0.091 / 0.048 / 0.016 |

## 4 ions

| Run | Cutoffs | Dimension | Retained weight | Wall time (s) | RMS vs converged | Max vs converged |
|---|---|---:|---:|---:|---:|---:|
| dense_paper_cutoff | [6, 6, 6, 6] | 4802 | 0.9748 | 56 | 0.0067 | 0.0188 |
| typical_paper_cutoff | [6, 6, 6, 6] | 4802 | 0.9748 | 41 | 0.0049 | 0.0152 |
| typical_converged | [9, 11, 11, 11] | 34560 | 0.9991 | 524 | – | – |
| typical_converged_plus2 | [11, 13, 13, 13] | 65856 | 0.9998 | 1191 | 0.0002 | 0.0006 |

Converged run: mean standard error 0.0086, R = 64.

## 5 ions

| Run | Cutoffs | Dimension | Retained weight | Wall time (s) | RMS vs converged | Max vs converged |
|---|---|---:|---:|---:|---:|---:|
| dense_paper_cutoff | [4, 4, 4, 4, 4] | 6250 | 0.7682 | 134 | 0.0201 | 0.0584 |
| typical_paper_cutoff | [4, 4, 4, 4, 4] | 6250 | 0.7682 | 14 | 0.0186 | 0.0577 |
| typical_converged | [5, 11, 12, 9, 21] | 411840 | 0.9990 | 2866 | – | – |
| typical_converged_minus2 | [3, 9, 10, 7, 19] | 140800 | 0.9959 | 667 | 0.0013 | 0.0027 |
| hybrid_spectator_mode5 | [5, 11, 12, 9] | – | nan | 795 | 0.0273 | 0.0781 |

Converged run: mean standard error 0.0103, R = 16.

## Schmidt ranks of propagated pure components (discarded weight 1e-4)

| Ions | Start | Periods | Bond dimension per cut (spin | m1 | ...) | Largest entropy (bits) |
|---:|---|---:|---|---:|
| 3 | vacuum | 3.0 | [2, 3, 2] | 0.42 |
| 3 | vacuum | 6.5 | [2, 3, 3] | 0.46 |
| 3 | vacuum | 13.0 | [2, 3, 2] | 0.26 |
| 3 | mean occupation | 3.0 | [2, 8, 4] | 1.94 |
| 3 | mean occupation | 6.5 | [2, 9, 4] | 1.99 |
| 3 | mean occupation | 13.0 | [2, 8, 4] | 1.76 |
| 4 | vacuum | 3.0 | [2, 3, 3, 2] | 0.31 |
| 4 | vacuum | 6.5 | [2, 3, 3, 2] | 0.26 |
| 4 | vacuum | 13.0 | [2, 3, 3, 2] | 0.48 |
| 4 | mean occupation | 3.0 | [2, 9, 11, 4] | 1.84 |
| 4 | mean occupation | 6.5 | [2, 11, 12, 4] | 2.00 |
| 4 | mean occupation | 13.0 | [2, 11, 12, 4] | 2.27 |
| 5 | vacuum | 3.0 | [2, 3, 3, 2, 2] | 0.32 |
| 5 | vacuum | 6.5 | [2, 3, 3, 2, 2] | 0.30 |
| 5 | vacuum | 13.0 | [2, 3, 3, 2, 2] | 0.34 |
| 5 | mean occupation | 3.0 | [2, 5, 11, 10, 3] | 2.06 |
| 5 | mean occupation | 6.5 | [2, 6, 12, 11, 3] | 1.86 |
| 5 | mean occupation | 13.0 | [2, 7, 16, 12, 4] | 2.06 |

