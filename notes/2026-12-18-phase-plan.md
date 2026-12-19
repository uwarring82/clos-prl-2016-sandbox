# Does a whole-period start grid miss rare reversals?

18 December 2026 · [Settings](../experiments/protocols/phase.json) ·
[Prior study](2026-12-18-forecast.md) at `ca9fbcb`

**Known before the full scan.** Among 3,001 matched centers, the earlier
study found a single reversal at 60 periods (start 120) and none at 72.
An exploratory scan over [119, 121] at length 60 gave 41 positive
starts out of 129 in two runs. One of those runs already misses every
integer start. We will label that neighborhood and ask what happens
elsewhere on the trace. The whole-trace fractional counts are unknown.

## Observable and grid

Use the [one-ion model](2026-12-18-windows-plan.md) unchanged, including
the projected exponential, thermal mean 0.8, spin up and no noise.
Both detunings evolve from preparation on the same clock. A length L
window at start u uses the sampled spin-z expectation at $u+k/r$ in
bare Rabi periods, $k=0,\ldots,rL-1$. Use the window's own mean and
the sample variance divisor $rL-1$. Let $d=s_{+0.70}-s_0$ be the
difference in temporal sample SDs at detunings in MHz. Verify the
negative 3,072-period reference at each setting. A reversal requires
$d>b$ with $b=0.001$. The near-tie interval includes both endpoints.

For L = 60 and 72 compare every valid start in the reference trace
[1, 3073). Use equal-weight integer cells $j=1,\ldots,3072-L$ and
within-cell phases $k/q$, $k=0,\ldots,q-1$. Use nested q from 1 to
128 in powers of two. Audit the final admissible start $3073-L$
separately. Include it in the closed-domain run and maximum checks,
exclude it from the rates so every phase has 3,012 or 3,000 anchors.
Also compare the common-center subset using $u=x+(72-L)/2$ for
$x\in[1,3001)$ and audit x = 3001. The full 60-period scan includes
the two additional six-period margins. No wrap or reset is allowed.

## Two meanings of missing

1. **Detection.** On the closed 1/128 grid count each maximal
   contiguous run of positive starts once. Record first and last
   sampled starts, peak and location, whether the run contains
   an integer, and whether it intersects [119,121] at length 60.
   Give the number of fine runs hit at each coarser resolution,
   the number of runs apparent on that grid, and the maximum d.
   Report whether each of the 128 shifted whole-period grids
   sees each run in aggregate through its hit count. Report
   discoveries outside the known region separately. A short run can
   fall between successive samples even for a favorable global rate.
2. **Frequency.** Compare the fraction of positive starts at phase
   zero to the fraction pooled over the 128 equally weighted phases.
   Give the counts per phase, their range, and how many phases have
   fewer, equal or more positives than phase zero. Report the signs
   of both rate differences separately. Call undercounting consistent
   across durations only if the integer rate is lower for both at
   the primary band and the direction persists under refinement.
   Even a consistent direction would describe these two traces.
   Uniform phase averaging has no preferred start phase by construction.

Use cutoff 30 and rate r = 64 as primary, then the other combinations
of cutoffs 30 and 40 and rates 64 and 128. Keep start resolution q
independent of r. At each setting separately report sensitivity to
$b=0$ and $0.002$ using the integer and dense grids. Keep overlapping
starts descriptive. There are no independent Bernoulli trials.

## Verification and between-sample check

Compare SDs and d on the full dense grids with separate real- and
complex-basis propagations and independently accumulated moments.
Require errors below $10^{-8}$ and identical labels. Compare previous
integer counts and the 129 known local differences at the three
prior settings. Verify direct slices at extrema and run boundaries.

For the primary band check for narrow excursions between adjacent
samples. Use the [finite spectral calculation](2026-12-18-spectral-plan.md)
to bound the first and second derivatives of each variance with
respect to u. Sum absolute amplitudes times the corresponding powers
of physical angular frequency. Include a conservative omitted-tail
bound. Propagate these bounds through the square root using a
positive lower bound on each variance. If $|d''|\le M$ and grid
spacing is h, the linear chord error is at most $Mh^2/8$ before
roundoff. Add a numerical guard of $10^{-8}$. Integrate the upper
and lower chords to bracket the positive fraction. A cell with
absolute secant slope greater than $Mh/2$ after allowing for
endpoint error is monotone. Bisect ambiguous cells up to eight
times. Report residual uncertainty and any extra runs, without
silently treating unresolved cells as negative. These checks are
conditional on numerical accuracy. The inner sampling rate stays
finite throughout.

OpenAI Codex prepared this plan for human review. See
[DFN verification and limits](../PROVENANCE.md#dfn-timestamp).
New code is MIT. Text and derived records are CC BY 4.0.

```sha256
63de3bde7488588c0f4d8efd9751e8374c68223dee91972f8def9a88ebb330c6  experiments/protocols/phase.json
b7bde26e993d82a5bd37f22eaa58553621f4b156579e1372f9a7b97ddac1bbdf  experiments/windows.py
b3c865b828babe910829f4e40663965fd329f51da7aa49b9c7d8a96c7fa6ba75  experiments/windows_check.py
f02fb7b7c0e10b75e586f7af18654dbae6a179ffd98674dc82ac48e1f3ebadd1  experiments/spectral.py
c4863797e64cef5e071b43a00c3845052ef1f0a2f82637367de070460b74fe78  experiments/forecast_score.py
e23246f920b62157553ce562b83d1806f84b7efb807290d87aa29bc4417171dc  experiments/forecast_miss.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
2bba9bd0f52c04cc22473576481f66fad09e7464b97776ea78187406025a6799  results/forecast/predictions.json
63a68cd3eb8d1f78ad01005098ec1c93a03e7006dc5ac04fd023f45cbdd42056  results/forecast/scores.json
ad6207fa829c60338cfa75309c921c835589e1d458b3df1665c242fddc06e750  results/forecast/miss.json
a3bad8dd8e8ca7bb13e88fe836b2e9d21ea10fd891409aed45b633e0b7745b20  notes/2026-12-18-windows-plan.md
44e0636c693bdb6ad286b7af71da98d88acf248b7f03c5e8e391b14c51ac99c0  notes/2026-12-18-spectral-plan.md
1e15ede22eee1e527ac85191cee7fc793c39917eed7bc967dd7fd28c6985ced1  notes/2026-12-18-forecast.md
```
