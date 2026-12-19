# One-ion observation windows • protocol before comparison

18 December 2026 · [Starting revision](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/3239af7) · [Frozen settings](../experiments/protocols/windows.json) · [Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3)

**Question.** How much does the temporal sample standard deviation of
the thermal expectation of spin z change between 12 and 3,072 bare Rabi
periods? Report the difference separately at each detuning, including
its sign. The [Figure 4 review](2026-12-18-review.md) motivated this
one-ion control. No comparison across these nested windows has been
run in this study at the time of writing. Earlier traces and the
[historical comparison](2026-12-18-comparison.md) are already known.

## Model and sampling

Use the [dense solver](../numerics/clos_ed.py) with the one-ion
[baseline](../numerics/params/fig2_N1_dense.json). Take the axial
frequency 0.724 MHz, bare Rabi frequency 0.730 MHz, Lamb–Dicke parameter
0.54 and mean occupation 0.8. Use the projected exponential with 30 extra
levels. Start at time zero with spin z equal to +1 and a thermal state
normalized on levels 0 through the cutoff. Positive detuning adds half
its value to the up block and subtracts half from the down block.
Use 0, +0.70 and +1.40 MHz as evenly spaced controls. No parameter fitting,
decoherence, projection noise, resampling, measurement data or random draws.

Write time as $x=0.730\,t$ for $t$ in microseconds. At each detuning
and cutoff, generate a single trace on $x=1+j/128$ for integers
$0\le j<3072\times128$. Subsample from index zero to obtain 64, 32 and
16 samples per period. Take nested prefixes of 12, 48, 192, 768 and
3,072 periods. All intervals are left closed and right open. Maintain
one Hamiltonian and initial state across all windows of a trace.
Use cutoffs 20, 30 and 40. The primary calculation uses cutoff 30 and
64 samples per period. The resulting 180 cells must all be reported.

## Outcomes and checks

- For each window compute the time mean and sample SD $s_L$ of
  $z(t)=\mathrm{Tr}[\rho(t)\sigma_z]$ using the window's own mean
  and divisor $n-1$, with $n=L$ times the samples per period. Also
  report the SD with divisor $n$ as a finite-sample convention check.
  The primary contrast is $s_{12}-s_{3072}$ in spin units. Report
  $s_{12}/s_{3072}$ as a secondary comparison when defined.
- At the primary settings partition the entire trace into 256 consecutive
  12-period blocks. Report the minimum, 10th, 50th and 90th percentiles
  and maximum of their sample SDs using linear interpolation, and the
  count strictly below the first block. Recombine the sums of squares
  within blocks and between block means to recover the full variance.
  These deterministic blocks may be correlated. Their spread describes
  dependence on window position and carries no sampling confidence level.
- For each detuning compare **all five SDs and the primary contrast**
  at cutoff 30 versus 40 at cadence 64, then at cadence 64 versus 128
  at cutoff 30. Require maximum absolute changes no larger than
  $10^{-5}$ and $10^{-3}$ respectively for numerical stability.
  Show the coarser controls too. The tolerances are operational choices
  for this study. Report failures without changing endpoints or criteria.
- Separately compare $|s_{768}-s_{3072}|$ at the primary settings
  with 0.001 as a late-window stability diagnostic. Keep 3,072 periods
  as a finite reference even when this test fails. No extrapolation to
  infinite time, statistical significance or mechanism is planned.
- At each detuning check the primary trace against independent direct
  matrix exponentiation at $x=0,1,13,193,3072+63/64$, including the
  spin-up initial condition. Require maximum absolute deviation below
  $10^{-8}$ and verify physical spin bounds within this tolerance.
  Stop and diagnose a propagation failure.

## Interpretation and provenance

The historical 82 versus 92 point choice remains unresolved. The new
regular grid deliberately uses different sample counts. The protocol
cannot identify the experimental selection or explain a five-ion
crossover. The pinned Hamiltonian differs from the inferred historical
finite exponential and fourth-order displacement. A long finite
reference is conditional on this model, grid and starting time.

Prepared by OpenAI Codex for human review. The [DFN procedure](../PROVENANCE.md#dfn-timestamp)
dates the protocol and manifest. This is a prospective numerical
control in an exploratory project. New code is MIT. Protocol and
derived results are CC BY 4.0.

```sha256
25bcc7ba319e53886c53d76325d2413d0d39a7d2fda004b8e132362b16df0753  experiments/protocols/windows.json
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
347745d7011cb2f813c34aac3741bdc599449bfb3b6117f1c47027e8a28f7b61  notes/2026-12-18-review.md
a2cab18af89d698edc197ee2fe88e825b58303d7d890be6887a170a4431f2750  notes/2026-12-18-comparison.md
f647824f104088fe84e70107638dbd396e544181ea669604e91d63d416aa82ad  notes/2026-12-18-deff.md
```
