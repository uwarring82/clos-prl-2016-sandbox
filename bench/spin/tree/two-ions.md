# Two-ion Julia result

19 December 2026 · OpenAI Codex · [Protocol](stage1-protocol.md) · [24 trajectories](runs2/) · [Scores](report2.json)

**The two-ion calculation passed all three sign cases.** The state is a chain with the spin in the middle and a physical oscillator and auxiliary on either side. Calling the package's tree routine on this geometry does not exercise a degree-three tensor junction. Three ions provide the first branching test.

| Detuning (MHz) | RMS vs ED | Max vs ED | Peak period | Cap 40 → 48 | Lower → selected cutoffs | Step 0.10 → 0.05 | Warm wall (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.0000481 | 0.000185 | 12.9 | 0.000620 | 0.000146 | 0.000146 | 122.37 |
| +0.700 | 0.0000569 | 0.000183 | 12.7 | 0.000753 | 0.000678 | 0.000162 | 116.41 |
| −0.700 | 0.0000573 | 0.000223 | 11.0 | 0.000564 | 0.000276 | 0.000170 | 115.95 |

Each comparison uses all 131 output times. Each independent refinement column gives the maximum absolute change. Every sign required extensions from caps 10, 16 and 24 through 32 and 40 to 48. The maximum difference from the dense reference was already below 0.003 at cap 32 for every sign. The last cap increment at 32 still changed the traces by more than 0.001. At cap 48 the comparisons used physical cutoffs (11,16) → (13,18), each including the named upper level. The final state kept all 14 and 19 corresponding auxiliary dimensions. The initial omitted probability was 1.91×10⁻⁶. The reference is projected lab-frame ED at cutoff 22.

One Julia process ran on an AMD EPYC 9V74 with one Julia and one BLAS thread. The total cold sweep took 1,687 s including about 123 s of Julia compilation, after package preparation. The last column times individual warm traces at the selected settings. The process peak was 1,590 MiB. Maximum squared-norm drift was 1.22×10⁻¹³ or less. Neither the timing nor the two-ion accuracy resolves the branching test.

## Sign check

At one period the projected ED signed difference was −0.681724 and the
tree value was −0.681715. The maximum absolute discrepancy of the
difference over 131 samples was 0.000371 at 12.7 periods. This derived
difference is descriptive. Each sign is scored independently. See
[paired values and pointwise differences](paired2.json).

![Two-ion traces and signed contrast with residuals](paired2.png)

![Two-ion convergence and timing by cap](two-ions.png)

To reconstruct these figures and the derived record from the repository root, run

```sh
python -I bench/spin/tree/paired.py 2 bench/spin/tree/paired2
python -I bench/spin/tree/plot_multi.py 2 bench/spin/tree/two-ions.png
```
