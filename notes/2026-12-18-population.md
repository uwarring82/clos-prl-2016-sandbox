# Which population coordinate reproduces Figure 4?

18 December 2026 · [Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3) · [Earlier effective-dimension note](2026-12-18-deff.md) · [Analysis revision](https://github.com/uwarring82/clos-prl-2016-sandbox/commit/202e83c)

**At five ions and cutoff 7, the archive gives 0.642883.** Normalizing
a sum of square roots of thermal probabilities reproduces that value.
The fraction of the stated thermal state actually retained is 0.934525.
That distinction matters when extending the numerical sweep to unit
population. At zero detuning it moves the estimated effective dimension
from 13.358 to 12.174 if the ordinary fraction is substituted.

This is a retrospective reconstruction by OpenAI Codex for human review.
The calculation changes only the coordinate used in postprocessing.
The [earlier replay](2026-12-18-deff.md) uses ordinary thermal weights
in Eq. (5). The original summary writer is still missing, so we cannot
attribute a particular implementation or intent. We leave the measured
fluctuations, historical tables and published scaling analysis unchanged.

![The five-ion positions in Fig. 6 and the two extrapolations for Fig. 4 at zero detuning](../results/population/population.png)

## 1. Predict both coordinates from the sweep

For independent modes, write $q_j=\bar n_j/(1+\bar n_j)$ and
$p_{\mathbf k}=\prod_j(1-q_j)q_j^{k_j}$. A cutoff $c$ includes $0,\ldots,c$
in **each** mode. A family of normalized sums is

$$
x_c(\alpha,M)=
\frac{\sum_{0\le k_j\le c}p_{\mathbf k}^{\alpha}}
     {\sum_{0\le k_j\le M}p_{\mathbf k}^{\alpha}}
=\prod_j\frac{1-q_j^{\alpha(c+1)}}{1-q_j^{\alpha(M+1)}}.
$$

The trace of the projected thermal state is $x_c(1,\infty)$. The
empirical coordinate $x_c(1/2,M)$ has the same form as a thermal sum
with ratios $\sqrt{q_j}$, which correspond to different occupations.
It cannot be interpreted as the ordinary trace at the listed occupations.

We inferred the exponent and reference cutoffs by inspecting the summary.
We used $M=100$ for one through four ions and $M=50$ for five. These are
exploratory choices. The program takes occupations and cutoffs from the
raw sweeps to predict both coordinates. It uses no summary field to
scale them. Each ion count has one common final coordinate across
detunings, giving **five distinct observations** in the 82-row table.

| N | c | Predicted previous | Predicted final | Summary column 2 | Ordinary final |
|---:|---:|---:|---:|---:|---:|
| 1 | 20 | 0.99969927 | 0.99979951 | 0.99979951 | 0.99999996 |
| 2 | 20 | 0.99902301 | 0.99930926 | 0.99930926 | 0.99999952 |
| 3 | 20 | 0.99782229 | 0.99844997 | 0.99844997 | 0.99999858 |
| 4 | 12 | 0.94920443 | 0.96419410 | 0.96419410 | 0.99962406 |
| 5 | 7 | 0.55867243 | 0.64288289 | 0.64288289 | 0.93452527 |

For five ions the input occupations are (0.2, 1, 1.1, 0.7, 2.3).
The infinite half-exponent product gives 0.6428182520. Finite products
for $M=49,50,51$ give 0.6428956875, 0.6428828882 and 0.6428722058.
Treating 7 as a level count gives 0.5586724311. Normalizing ordinary
probabilities through level 100 changes their fraction by less than
$10^{-14}$. The other four systems do not uniquely fix a large $M$.

The factored expression matches all five reported fractions within
$1.7\times10^{-10}$. To investigate the residual, we also added
$\sqrt{p_{\mathbf k}}$ sequentially in binary64, with the last index
varying fastest and a running sum across slices. The largest absolute
difference fell to $2.7\times10^{-15}$. The five-ion denominator alone
has $51^5$ terms. Its rounding depends on summation order. The factored
product is the more accurate evaluation of the mathematical sum.
The sequential version is useful for tracing numerical provenance.

The July 30 microcanonical summary supplies three additional cutoffs
for $N=3,4,5$. We verified the occupations against those sweeps.
At $c=16,8,5$ the same rule predicts 0.9939228431, 0.8570829658 and
0.4588899323 respectively. All three agree within $3\times10^{-15}$
in this sequential replay. The first two ion counts repeat the original
settings. This check covers the population column only.

## 2. Test the centers and half-widths together

The [authors’ supplement, pp. 9–10][paper] describes a bound at the
last cutoff and another obtained by extending the last slope to $x=1$.
It uses their average as the center and a quarter of their separation
as the systematic half-width. Let $u=d_{c-1}$, $v=d_c$ and

$$
f=\frac{1-x_c}{2(x_c-x_{c-1})},\qquad
a=f(v-u),\quad C=v+a,\quad W=|a|/2.
$$

We compare $C$ with column four and $W$ with **half of column five**,
as established in the [earlier artwork check](2026-12-18-deff.md).
The 82 rows include settings absent from Fig. 4(b). The bars are
systematic estimates. They are separate from the rounding intervals
below.

For five ions at zero detuning, $u=10.110$ and $v=11.151$ give
$f=2.12038459$, $C=13.35832036$ and $W=1.10366018$.
The ordinary trace gives $f=0.98317435$, $C=12.17448450$ and
$W=0.51174225$. Across those 15 detunings the largest absolute
residual of the ordinary center is 7.66707 at 0.90 MHz.
This is a sensitivity test. It does not validate either linear
extrapolation as an estimate of the untruncated dynamics.

**Direct comparisons.** Require absolute errors at most $10^{-6}$ in
both coordinates. The two error columns below are maxima for the signed
secant. The last column tests a second, exploratory rule.

| N | Rows | Secant matches | Max center error | Max half-width error | Nonnegative fit matches |
|---:|---:|---:|---:|---:|---:|
| 1 | 19 | 12 | 8.97 × 10⁻⁴ | 4.49 × 10⁻⁴ | 12 |
| 2 | 23 | 17 | 1.71 × 10⁻³ | 3.52 × 10⁻⁴ | 17 |
| 3 | 11 | 7 | 3.02 × 10⁻³ | 9.85 × 10⁻⁴ | 10 |
| 4 | 14 | 14 | 2.79 × 10⁻¹¹ | 1.40 × 10⁻¹¹ | 14 |
| 5 | 15 | 15 | 2.71 × 10⁻¹⁰ | 1.35 × 10⁻¹⁰ | 15 |
| Total | 82 | **65** | | | **68** |

Nine of the 17 misses have identical printed endpoints, three rise and
five fall. For a decline, fitting a line with a free intercept and
nonnegative slope by least squares to the two endpoints gives a constant
$(u+v)/2$. Keeping $v$ as the first bound gives $a=(u-v)/4$.
This explains the offsets for three ions at 0.40, 1.20 and 2.00 MHz.
It is a candidate mechanism identified after seeing the differences.
The archive provides no evidence of the actual optimizer.

## 3. What can rounding explain?

Allow each printed input to vary independently by $r=0.0005$. Hold the
summary center and half-width fixed. The signed secant gives a center
radius $(1+2f)r$ and a half-width range from
$f\max(0,|v-u|-2r)/2$ to $f(|v-u|+2r)/2$. These marginal tests admit
78 centers and 79 widths. To match **both** with the same pair of
inputs, invert the prediction. With $A=2W$, the possibilities are

| Branch | Required last value | Required previous value |
|---|---:|---:|
| Upward secant | $C-A$ | $C-A-A/f$ |
| Downward secant | $C+A$ | $C+A+A/f$ |
| Constant fit after a decline | $C-A$ | $C-A+4A$ |

The machine record gives the least required input radius, the larger
of the two absolute corrections minimized over allowed branches. Use
closed intervals with $10^{-10}$ numerical slack. The upward branch alone
admits 76 rows. Both secant signs admit **77**. The extra three-ion row
at 0.40 MHz lies on the rounding boundary and depends on tie handling.
The upward and constant branches together admit **80**. Two settings
remain outside that model even with rounding.

| N | MHz | u | v | Reported C | Reported W | Minimum radius for nonnegative fit |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.80 | 1.252 | 1.253 | 1.253102764 | 0.000051382 | 0.000897236 |
| 2 | 0.70 | 4.481 | 4.480 | 4.480502319 | 0.000251159 | 0.001009276 |

Compatibility means some pair in the rounding rectangle works.
To test a specific alternative we recomputed both endpoints for all
42 one- and two-ion settings with the earlier fourth-order dense solver.
All 84 endpoints round to their archived values. Applying the signed
secant directly to the unrounded pairs gives **zero of 42** joint matches
at $10^{-6}$. The historical input precision and fitting routine remain open.

## 4. Cross-checks against the authors’ vector artwork

**Figure 6.** The caption gives mean occupation 1 for every mode.
We calibrated six horizontal ticks and matched 79 bar stems with
symbol positions. The infinite half-exponent product gives RMS
$1.67\times10^{-6}$ and maximum error $3.50\times10^{-6}$. All 79
are within $5\times10^{-6}$. The ordinary fraction gives RMS 0.2051
and zero matches. For five ions at cutoff 1 the plotted coordinate is
0.0312484, compared with 0.03125 and 0.237305, respectively. The artwork
cannot distinguish finite from infinite normalization here.

**Figure 1(c), five ions.** The theoretical July 30 sweep has one
common occupation of 1. Its archived summary nevertheless carries
0.642883, as in Fig. 4. Applying the Fig. 4 occupations to that sweep
reproduces all 16 archived centers within $1.6\times10^{-8}$.
The artwork tells a different story. Using equal occupations gives
0.724197 (Table II reports 0.72) and matches the 15 vector centers
through 2.8 MHz within 0.000616 and half-widths within 0.000356.
The archived centers miss those paths by up to 6.798. The remaining
3.0 MHz setting lies beyond the frame.

We matched this ordered grid without using vertical position.
The horizontal calibration favors a frequency divisor of 0.709 MHz
(maximum detuning error 0.000085 MHz), compared with 0.710 in the raw
sweep (0.00403 MHz error) and 0.700 in the caption (0.03547 MHz error).
The divisor may reflect a plotting convention. This comparison illustrates
why the presence of a summary file alone cannot identify the figure input.

## 5. Reproduction and limits

[Fig. 4 script](../experiments/fig4_population.py) · [82 comparisons](../results/population/fig4.json) · [Fig. 6 extraction](../experiments/fig6_population.py) · [79 positions](../results/population/fig6.json) · [Fig. 1 control](../experiments/fig1_population.py) · [15 positions](../results/population/fig1.json) · [Plotter](../experiments/population_plot.py)

Use the [public legacy collection][archive] at
`b7f1d7bea783d98119781ff2966b3939f9958346` and the [authors’ v2 PDF][paper].
The scripts pin the PDF bytes and numerical inputs by SHA-256, with CRLF
normalized to LF for the tables. The JSON files record input digests,
execution times and versions. Errors are predictions minus references.
The published article is [Clos et al., Phys. Rev. Lett. 117, 170401
(2016)](https://doi.org/10.1103/PhysRevLett.117.170401). The final APS
paths remain unverified. No private notebook or measurement file is used.

Run at the analysis revision above or its accompanying evidence commit.
Set DYNAMICS to the legacy repository root and AUTHOR_PDF to the PDF.
Used Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8,
PyMuPDF 1.26.6 and OpenSSL 3.5.10. Expect platform-dependent final
digits and timing. The plotter reads the stored JSON. The tests replay
the population sums and interval checks offline. Full diagonalizations
and PDF extraction are separate steps.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I experiments/fig4_population.py "$DYNAMICS"
python -I experiments/fig6_population.py "$AUTHOR_PDF"
python -I experiments/fig1_population.py "$AUTHOR_PDF" "$DYNAMICS"
python -I experiments/population_plot.py new-plot.png
python -I tools/verify_notes.py 2026-12-18-population
(cd numerics && python -m pytest -q)
```

[DFN verification](../PROVENANCE.md#dfn-timestamp) binds this note and
manifest to an issuance time. Historical authorship and processing
details need separate evidence. New code is MIT. The note, diagnostic
plot and derived analysis are CC BY 4.0. Original sources retain their
own terms.

[archive]: https://github.com/uwarring82/iontrap-dynamics/tree/b7f1d7bea783d98119781ff2966b3939f9958346/legacy/clos%202016%20prl
[paper]: https://arxiv.org/pdf/1509.07712#page=9

```sha256
47cdf38f3c67783db20111c46b9549ec6adeefd9b24fcabd251450707c6cf5e3  experiments/fig1_population.py
e3a0800d89d2b3f6fa8d81b6971be208ddc4e5bae18eb6609f83e73c403cab1a  experiments/fig4_population.py
1ec04a3f2911e799d5ded75ced1b0e39f5caa236f18abfd22174dac5fd2ef56f  experiments/fig6_population.py
2a068aa2a6a618c72cbf10cd063795a2f28676f097bcc3f4778fbb6fd3c9f2ca  experiments/population_plot.py
d7678aa7e0937adc1735318042ebee9cba2d1f1dd1d92a4eb1b78815562607d2  experiments/deff_history.py
e001750a1e43b0a4b7f9aebb23612b47d87809635e062f3181ce4687e6711074  experiments/fig3_legacy_links.py
fca39ddc96141d8f73edcbb4905fc020eed1965c2494d20e89620e5fe90dbd4a  experiments/clos_figure_check.py
ee3a8b48618137cb175477283975e64757692079ae16e96815df4e2fb3cd815f  tools/strip_png_text.py
de966bfce5e9e7669e10bf78e6e41838ce9adbdae1a66f9d51756b28b471e893  numerics/test_fig4_population.py
500beb03c032abab3f696e153c2a1a71779a5e5a3791665d7a2e3ca29b058253  results/population/fig1.json
82f4ff240383f2ef943bd00b548428549b10e91e24661fbdbd0f23a6c52ef65a  results/population/fig4.json
bea076438f05c45c04d3aa5b470edae1aff1ca8c2fdc9bba704a81272d0fda7d  results/population/fig6.json
7511ca7a1f979cad9ceeb4c66fefc7489eb0cd6a3b85a936414ce72ac597c3b8  results/population/population.png
```
