# Joint overlap and spin benchmark · Design for review

20 December 2026 · Companion to the [relaxation protocol](../../notes/2026-12-20-relax-plan.md). The ED relaxation study can run independently. This is a proposed design for a **later** stochastic benchmark. Before any sampling, freeze the executable benchmark, seed streams, batch counts, quadrature and resource limits separately. No stochastic coverage or five-ion result is claimed here.

## Measure uncertainty at small sample sizes

Use the full spin-up thermal support of each finite dynamics box, with the original geometric probabilities. Keep a common Hamiltonian, support and sampling grid within every comparison. The [previous column benchmark](../../notes/2026-12-20-mix-results.md) is a numerical implementation check on restricted supports.

- Primary validation at two and three ions, +0.70 MHz, cutoffs 22 and 12. Validate lag 0 through 12 periods, including intervals of 1/20 and 1/40 period. Also compare the spin windows from [1,5] through [21,25]. Reuse draws across lags, windows and observables. Separate reference quadrature error from stochastic error.
- Four ions at +0.70 MHz, cutoff 8, are a separate large-box test. Match the [archived spectral benchmark](../../notes/2026-12-20-fig4-return.md) by converting the normalised dimension back to raw purity. Budget a blocked ED calculation of the variance operator. No extrapolation of the two- or three-ion noise level can substitute for this check.
- Proposed primary endpoint is empirical coverage at **16 draws** for a nominal 95% interval on the phase-averaged integrated purity. Use 2,000 independent batches per setting with nested prefixes of 8, 16, 32 and 64 draws. Count every interval, including nonpositive lower endpoints. Report a binomial Wilson interval on coverage, bias, RMSE, average interval width and frequency of unbounded inverses. Compare a Student interval using sample variance with a normal interval using the exact population variance. Neither calibration is guaranteed at small sample size. At 95% coverage the Monte Carlo SE with 2,000 batches is about 0.49 percentage points. A proposed target is 93–97% observed coverage in each primary setting.
- Sample the integrated quadratic form directly for the large coverage study. Separately validate the actual propagation and spin pipeline with common phase draws against small-system ED. Validate both the two-vector and phase-averaged overlap estimators at equal propagation cost. State the number of independent propagated batches and the spin interval method in the execution freeze. Direct quadratic-form samples alone cannot test a spin trace.

## The exact variance depends on the estimator

Let W be the diagonal matrix of retained spin-up weights, U the spin-up to spin-up block of the propagator at lag τ, and u and v independent vectors of independent uniform unit phases. Put $z=\sqrt W u$ and $y=\sqrt W v$. The estimators $X=|y^\dagger U z|^2$ and $Y=(Uz)^\dagger W(Uz)$ have equal means. Y averages over v analytically. Use a single u along the entire trajectory.

With triangular integration weights $h_j$ including the quadrature rule, form

$$
K=\sum_j h_j\sqrt W U_j^\dagger W U_j\sqrt W,\qquad
q=u^\dagger K u,\qquad E[q]=\mathrm{Tr} K,\qquad
\mathrm{Var}(q)=\sum_{a\ne b}|K_{ab}|^2 .
$$

This exact identity follows by cancelling unmatched independent phases in the fourth moment. It applies to Y integrated **before** computing its variance. X has extra conditional variance. Different lags from the same vector are correlated. The relative noise depends on the off-diagonal weight of K compared with its trace.

For the continuous forward integral, the corresponding energy-pair kernel with $x=2\pi(f_i-f_j)T$ in cycles per drive period is

$$
2\int_0^1 (1-u)e^{ixu}\,du =
\mathrm{sinc}^2(x/2)+2i(x-\sin x)/x^2
$$

with sinc defined by sin(x)/x and value one for the full kernel at zero. The trace gives the usual real purity. Omitting the imaginary term changes the forward single-draw variance in general. For discrete coverage tests use the exact weighted exponential sum at the actual nodes. Report coverage against both the grid mean and the continuous ED reference.

Invert only the grand mean purity. For m draws the leading fractional bias is $\mathrm{CV}^2/m$, giving 0.01–0.09% for the suggested 4–12% single-draw relative SD at m = 16. These are pilot assumptions. Transform a positive interval [L,H] into [1/H,1/L], leaving the upper end unbounded if L ≤ 0. For gain, multiply those limits by the known initial purity. Report whether coverage is lost through sampling, deterministic integration bias or an inappropriate interval construction.

## Spin fluctuations on the very same draws

Let $x_r$ be the spin trace on draw r, the difference of the up and down squared norms of the propagated vector. Its expectation is the raw spin signal. Within an L-point window put $c_r=x_r-\overline{x_r}$, with the bar denoting a time average. The ordinary temporal variance of the mean trace contains positive sampling variance. An unbiased estimate of the temporal sample variance of the ensemble spin is

$$
\widehat V=\frac{\|\sum_r c_r\|^2-\sum_r\|c_r\|^2}{m(m-1)(L-1)} .
$$

Only independent cross-draw products remain. Keep signed estimates, including negative values. Flag unresolved SDs instead of clipping. Check interval coverage for the paired difference $V_{21:25}-V_{9:13}$ using the same draws in both windows. Report the plug-in variance separately. Resample whole trajectories and preserve the pairing. Coverage for purity does not imply coverage for spin variance.

[Two exact toy checks](moments.py) enumerate the phase moments, compare the forward kernel with quadrature, and test the spin variance correction.

## Five-ion extension

For any later five-ion run, carry the [seven original detunings and gain envelopes](../../notes/2026-12-20-prep-amend.md) forward. Preserve the 12-period purity integral and spin SD on [1,13]. Propagate through **at least period 25** to measure all six four-period windows starting at 1, 5, 9, 13, 17 and 21. Report the paired variance contrast above as the late-window endpoint. Precommit a longer extension before seeing results if testing persistence to period 49. Five-ion spin traces alone cannot supply an infinite-time reference. Leave the old SD centres as conditional model outputs. No numerical threshold for equilibration follows from those centres.
