# Protocol for time-matched one-ion windows

18 December 2026 · [Starting revision](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/372bdf5) · [Frozen choices](../experiments/protocols/paired.json) · [Previous results](2026-12-18-windows.md)

**How often is the ordering from the first short window repeated?**
At 12 periods the +0.70 MHz spin fluctuation exceeded the zero-detuning
fluctuation. The opposite ordering held for the four longer prefixes
in [PR #9](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/9).
Those data, the first pair and the marginal block summaries are known.
The paired counts have not been evaluated for this study. We fix the
following analysis before computing them. This is a follow-up on
previously explored deterministic dynamics.

## Primary comparison

Use the [previous protocol](2026-12-18-windows-plan.md) unchanged at
0 and +0.70 MHz. Keep spin up at preparation, the normalized thermal
state, projected exponential, drive and all other parameters fixed.
There is no noise. Use cutoff 30 and 64 samples per bare Rabi period.
Pair only windows with exactly the same start and length on both traces.
Keep the phase evolution from time zero throughout. No resetting,
wrapping or sorting by amplitude is allowed.

For each detuning $f$, let $s_f(x,L)$ be the temporal sample SD of
$\langle\sigma_z\rangle$ on the half-open interval $[x,x+L)$, with
its own mean, $n=Lr$ points at rate $r$ and divisor $n-1$. Use

$$
d(x,L)=s_{+0.70}(x,L)-s_{0}(x,L),\qquad d_* = d(1,3072).
$$

For the primary comparison take $L=12$ and $x=1+12j$ for $j=0,\ldots,255$.
The primary outcome is the fraction with $d>0.001$ out of **all 256**
pairs, conditional on $d_*<-0.001$. Report separately $d<-0.001$ and
near-ties $|d|\le0.001$. Include ties in every denominator. Recompute
the long reference at each cutoff and cadence. If it does not clear
the negative threshold, report the counts without interpreting positive
values as reversals. The long reference includes the short windows.

The band is a descriptive resolution choice in spin units, motivated
by the previous cadence tolerance. It has no experimental uncertainty
interpretation. Also report the strictly positive count with band zero,
the count above 0.002, and the primary classification excluding the
known first pair. Save both SDs and the difference for each primary
pair in chronological order. Report the minimum, 10th, 50th and 90th
percentiles and maximum of the differences with linear interpolation.

## Secondary checks fixed in advance

1. **Start time.** At primary numerical settings shift the first start
   by each of 0 through 11 whole periods. At each offset take all
   complete non-overlapping 12-period windows ending by 3,073. Report
   the three counts and denominator for each offset. The pooled list
   of all integer starts is an overlapping sensitivity check.
2. **Duration.** At primary numerical settings use 12, 48, 192 and
   768 periods. For each length compare all complete disjoint blocks
   from 1, and separately all integer starts from 1 through $3073-L$
   inclusive. Record how many differences are positive beyond the
   band, near-tied or negative beyond the band. No interpolation
   between tested lengths or fitted crossover.
3. **Numerics.** For the same 256 primary start times, repeat at
   cutoffs 20, 30 and 40 crossed with rates 16, 32, 64 and 128.
   Save the differences, maximum absolute change relative to the
   primary differences and counts of individual class changes and
   direct positive-to-negative or negative-to-positive switches.
   Flag changes exceeding 0.00001 on raising the cutoff alone to 40
   or 0.002 on doubling the rate alone to 128. Report any such
   failure without retuning. Count pairs positive beyond the band
   under all four combinations of cutoffs 30 and 40 and rates 64 and
   128. Also count those positive at any of the four. The interval
   between these counts measures numerical sensitivity only.
4. **Verification.** Reproduce the earlier prefix SDs at both
   detunings, all cutoffs and cadences. Verify primary differences at
   all integer starts and lengths independently using the real-basis
   calculation and direct SDs of sliced traces. Require absolute errors
   below $10^{-8}$ and matching three-way classifications. Check
   physical spin bounds within $10^{-8}$. Stop and investigate a
   verification failure. Keep it separate from a sensitivity flag.

All fractions refer to this finite time grid. Blocks can be correlated,
overlapping windows reuse samples, and the long reference is finite.
No binomial errors, independent-trial claims, experimental mask
inference or explanation of the five-ion behavior is proposed.

Prepared by OpenAI Codex for human review. See the [DFN procedure](../PROVENANCE.md#dfn-timestamp).
New code is MIT. This protocol and derived results are CC BY 4.0.

```sha256
e00655d1f760fdae4719953b7450dc8340aed7652ec6368300f9a4b32e6681e7  experiments/protocols/paired.json
25bcc7ba319e53886c53d76325d2413d0d39a7d2fda004b8e132362b16df0753  experiments/protocols/windows.json
b7bde26e993d82a5bd37f22eaa58553621f4b156579e1372f9a7b97ddac1bbdf  experiments/windows.py
b3c865b828babe910829f4e40663965fd329f51da7aa49b9c7d8a96c7fa6ba75  experiments/windows_check.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
84f7c976f79ede221f8309a31d2f93c7b7e1e1b8afe04e350d39e61200b3c994  numerics/params/fig2_N1_dense.json
d8d0c7837dad001f8692dd10fde7a8d4617447a3aa0cbec40a36eb1829f0de49  results/windows/run.json
879bf8ceed63b260ebbb8a46ee65f847edf6f108c06ef471b4dbfca96e8bf227  notes/2026-12-18-windows.md
a3bad8dd8e8ca7bb13e88fe836b2e9d21ea10fd891409aed45b633e0b7745b20  notes/2026-12-18-windows-plan.md
```
