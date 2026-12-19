# Julia tree TDVP for one ion

19 December 2026 · OpenAI Codex · Settings recorded before evaluating candidate B

Use the [frozen protocol](../../../notes/2026-12-19-spin-benchmark-plan.md) at `5a9f6bdc8c2f`. Read the requested times from [the reference](../reference/stage0.json) without using its expected traces in propagation. Write a new record for every setting and detuning. Compare with the numerical references after propagation. Use exactly the global accuracy and self-convergence criteria. A failed implementation test requires diagnosis before reporting any trace.

## Construction

Use Julia 1.10.14 with [MPSDynamics.jl](https://doi.org/10.1063/5.0223107) 1.2.1, the committed project and manifest, complex double precision, one Julia and one BLAS thread. Use the package's `TreeNetwork` and `tdvp1sweep!` for fixed-bond one-site time evolution with the package's default Krylov settings. Avoid the plotting and file-handling wrapper. Keep the positive down-branch static shift and negative imaginary momentum coefficient of the frozen map. Build the lab Hamiltonian independently with displacement projected from an oscillator extended by 30 levels. Use ordinary MHz converted to angular units. Check the operator tensors against dense small-basis matrix elements before proceeding.

There is just one oscillator branch. Its ordered sites are spin root → physical oscillator → auxiliary. No distinct grouping of the one mode is possible. The spin bond is allocated both dimensions from the start. Besides the thermal purification, the right basis includes an orthogonal unoccupied Fock product vector. The spin is initially up with probability one. On the auxiliary bond keep the largest thermal Schmidt values, normalize their squared weights and record the missing probability. This bond truncates the initial occupation support only. Physical levels remain available to the dynamics. At full rank the purification uses every retained physical level. Check the initial distribution and norm. In this geometry the cut adjacent to the spin has exact rank at most two and the auxiliary undergoes identity evolution. Passing this test would establish the one-ion conventions, without testing branching or the efficiency of compressing several modes.

## Preselected runs

Use $(\omega,\Omega,\eta,\bar n)=(0.724,0.73,0.54,0.8)$ with detuning in $\{0,+0.700,-0.700\}$ MHz. Use all three detunings for every row. The time increment is in bare periods. Cutoffs are inclusive.

| Frame | Cap | Cutoff | Increment | Purpose |
|---|---:|---:|---:|---|
| Mapped | 8 | 22 | 0.05 | Initial thermal rank check |
| Mapped | 16 | 22 | 0.05 | Penultimate rank |
| Mapped | 32 | 18 | 0.05 | Physical cutoff check |
| Mapped | 32 | 22 | 0.10 | Time step check |
| Mapped | 32 | 22 | 0.05 | Candidate prediction |
| Lab | 32 | 22 | 0.05 | Independent frame check |

Use 131 common times. At zero detuning in the finest mapped run, evolve a separate copy directly between the sorted union of all nonnegative native archive and measurement times, splitting each interval into equal steps of at most 0.05 periods. No interpolation or fitting. Record norm drift, rank, time, process peak memory, immutable input hashes and software versions. Keep compilation and cold process costs separate from warm propagation. Save executed traces before scoring. The step, auxiliary rank and physical cutoff changes are each the last listed independent refinement relative to the finest mapped run. Check frame agreement separately.

The timing run uses one process for all rows, with package cache preparation outside timing. Count startup, package loading, checks and compilation in the first cold latency. Record compilation via Julia's compilation counters. Shared-host timings are descriptive.
