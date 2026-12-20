# Full-memory influence-functional calculations

19 December 2026 · OpenAI Codex · Candidate A · [Initial settings](protocol.md) · [Follow-up design](diagnostics.md)

**Stage 0 remains unresolved.** Direct TEMPO and PT-TEMPO both ran on an undamped discrete oscillator. Neither delivered the entire requested window on this host. The longest saved direct prefix is 1.752 bare periods at zero detuning. A partial process tensor does not yield a trajectory. No bath-memory truncation, fitted damping or post-normalization was used.

## Full-window attempts

The [runner](run_tempo.py) uses a unit down-projector coupling, ordinary frequencies converted to angular units and the positive displacement shift on the down branch. It evaluates exact integrals of the discrete correlation with a subclass of OQuPy's CustomCorrelations. Twelve comparisons against the built-in numerical integrals agree to within 4 × 10⁻¹⁶. Rank is the largest bond after a completed compressed update. The effective input to the solver is the full history. The size of that representation can grow rapidly even for one oscillator.

The initial wall limit was 7,200 s per run. A 1,536 MiB peak-RSS check after each update and a 2,560 MiB address-space limit protected the concurrent work. The RSS check can overshoot between updates. The long runs all used 0.04 µs and a relative compression threshold of 10⁻⁶. For zero detuning we requested 504 steps to include the 14.7-period archive. For the other direct runs we requested 446 steps to cover 13 periods. The PT build would have been shared over all three signs.

| Attempt | Saved updates / requested | Peak bond | Peak RSS (MiB) | Seconds |
|---|---:|---:|---:|---:|
| Direct, 0 MHz | 55 / 504 | 188 | 1,741 | 121.7 |
| Direct, +0.700 MHz | 55 / 446 | 188 | 1,757 | 113.2 |
| Direct, −0.700 MHz | 55 / 446 | 187 | 1,744 | 110.0 |
| PT construction | 9 / 504 | 195 | 2,290 | 92.7 |
| Direct retry, 0 MHz | 60 / 504 | 242 | ≥ 2,866 | ≥ 216.1 |
| PT retry, last saved checkpoint | 5 / 504 | ≥ 60 | 3,589 sampled | 131.9 |

Each initial direct prefix covers only 17 common samples ending at 1.6 periods. Its maximum deviation from ED at zero, positive and negative detuning is 0.00574, 0.00357 and 0.00266 respectively. None can count as a full-window test. No native-grid score is assigned to these partial records.

The direct retry used a 4,096 MiB threshold with a 5,120 MiB address-space limit. The process was killed with [exit 137](direct_large.exit.json). The shell did not establish the cause. The last saved checkpoint provides lower bounds on time and peak memory. The [additional PT monitor](pt_large.guard.json) stopped the child at 3,589 MiB sampled RSS. The record was saved only every five sweeps. The last saved rank and sweep are lower bounds. The table gives clock and memory from the monitor for that attempt. The plot shows only completed saved updates.

![Bond and resident memory history at two allocations](resources.png)

## Independent short-window diagnostic

After the first two resource stops we fixed an interval through 0.3 bare periods, with a new full-memory process tensor built just for this short interval. Four common samples are covered. The table shows the largest absolute discrepancy from dense ED across the three signs at those four samples after linear interpolation. The [summary](summary.json) also retains internal-mesh checks and comparisons of the two OQuPy algorithms at the exact same times.

| Step (µs) | Relative threshold | Direct | PT |
|---:|---:|---:|---:|
| 0.04 | 10⁻⁶ | 0.003571 | 0.003571 |
| 0.02 | 10⁻⁶ | 0.000871 | 0.000886 |
| 0.01 | 10⁻⁶ | 0.000803 | 0.001619 |
| 0.01 | 10⁻⁷ | 0.000169 | 0.000147 |
| 0.01 | 10⁻⁸ | 0.000151 | 0.000233 |

On the 42-step internal mesh, at 0.01 µs and 10⁻⁸ the two methods differ by at most 0.000098. Smaller steps alone did not always improve the answer at fixed compression. The highest-resolution check is consistent with the physical conventions over a short interval. This diagnostic cannot establish convergence through revivals.

## Replay

Run inside a scratch copy of this directory using Python 3.12.16 on Linux. For fresh outputs move the existing run JSONs and the short directory aside in that copy. The scripts refuse to overwrite those records. Use a separate environment for [these requirements](requirements.txt) because OQuPy 0.5.0 requires NumPy 1.x. A full-window attempt may consume substantial memory. The monitoring uses the OQuPy 0.5.0 backend's internal state to record progress after updates.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I run_tempo.py direct zero 0.04 1e-6 direct_zero_04_6.json
python -I run_tempo.py pt zero 0.04 1e-6 pt_zero_04_6.json
python -I short.py short
python -I run_tempo.py direct plus 0.04 1e-6 direct_plus_04_6.json
python -I run_tempo.py direct minus 0.04 1e-6 direct_minus_04_6.json
python -I run_tempo.py direct zero 0.04 1e-6 direct_large.json --rss-limit 4096
python -I guard.py pt_large.json
```

The two initial attempts ran concurrently. The higher-memory retries ran sequentially. Wall times reflect contention on this shared host. To audit the saved records without running OQuPy, use the reference Python environment and run these commands from the original directory.

```sh
python -I summarize.py > replay-summary.txt
python -I plot.py replay.png
```

The summary reads only the stored trajectories and the fixed one-ion inputs. It computes its internal-mesh ED check with the pinned dense solver. Files ending in `.exit.json` or `.guard.json` record interruptions separately from raw runner checkpoints. Slightly different wall times, ranks or last checkpoints can occur on another machine.
