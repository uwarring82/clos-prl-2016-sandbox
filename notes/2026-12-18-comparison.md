# Which one-ion calculations agree with the figures?

18 December 2026 · [Issue #3](https://github.com/uwarring82/clos-prl-2016-sandbox/issues/3) · [Comparison PDF](../results/figures/Clos-2016-figure-comparison.pdf) · [Run output](../results/figures/comparison.txt)

The solid curves in Fig. 2(a,b) favor a finite oscillator with levels 0 through
10 at the inferred settings. Supplemental Table II lists 20. The cutoff effect
is about 300 times smaller in RMS than the mismatch to the measured series on
the same time grid. This is a retrospective reconstruction by OpenAI Codex,
pending human review. All data were visible during analysis.

## Evidence and scope

The [PRL](https://doi.org/10.1103/PhysRevLett.117.170401) supplies the text,
captions and Eqs. (5)–(7). Coordinates come from the authors’ [v2 manuscript](https://arxiv.org/abs/1509.07712v2)
of 20 October 2016, pp. 3–5. See also its supplement, pp. 10, 12 and 13.
The final APS artwork and historical driver remain unverified. Any other PDF
requires fresh path identification and calibration.

The [script](../experiments/clos_figure_check.py) checks the source PDF and
five historical data files from PR #2 at `d7b674b` by SHA-256. It reads
Bézier endpoints in order, calibrates the axes from ticks and frames, and
compares vertical values on the nominal time grid. The zero-detuning PDF path
has 201 knots including 24 clipped by the frame. The maximum difference in
horizontal coordinate is 0.000068 Rabi periods. No readjustment of measurement
times was made. Unweighted RMS is in spin expectation units.

| Target | Count | Finite cutoff 10 | Finite cutoff 20 |
|---|---:|---:|---:|
| Archived simulation at zero detuning | 201 | 3.90e-14 | 4.99e-4 |
| Fig. 2(a) in frame | 177 | 2.88e-5 | 4.94e-4 |
| Fig. 2(b) in frame | 179 | 2.62e-5 | 3.54e-4 |
| Measurements in Fig. 2(a), 1 ≤ x ≤ 13 | 82 | 0.15706 | 0.15718 |

Here x is time in bare Rabi periods. Both panels use the axial frequency
0.724 MHz, mean occupation 0.75 and η ≈ 0.531031. Panel (a) uses the
0.735 MHz drive [inferred previously](2026-12-18-fig2-archive.md). In (b),
0.1 µs steps imply 0.727 MHz and a scan of 0.600–0.850 MHz in 5 kHz
steps selects +0.700 MHz detuning. The RMS for (b) uses those retrospectively
chosen parameters. Among the 89 in-frame experimental centers in (a), the
RMS against the archive is 2.69e-5. On the 82 measured times within [1,13],
the cutoff changes the prediction by 0.000515 RMS. The model residual rises
from 0.090 to 0.203 RMS between the first and last 41 points.

## Unresolved analysis choices

- All 179 one-ion half-bars fit sqrt((1 − z²)/400) at about 1.1e-5 RMS,
  where z denotes the plotted spin. The text reports 500 repetitions.
  The effective graphical denominator cannot determine the shot count.
  Check the detection correction and plotting code. The archived error
  column differs by 0.00388 RMS in (a).
- The upper histogram in (c) totals 92 counts. In (b), 83 visible points
  lie in [1,13]. Their bin counts fit within the histogram with nine
  additional entries across four bins. Their times are unknown.
- Separately, resampling zero-detuning data with replacement 100,000 times
  (NumPy default_rng seed 20261218) gives bootstrap averages of the mean and
  sample SD with one bootstrap SD. The 82 points in [1,13] give
  −0.012 ± 0.029 and 0.265 ± 0.020. All 92 post-transient points through
  14.35602 give −0.019 ± 0.027 and 0.260 ± 0.018, matching one of the
  three zero-detuning markers in Fig. 3 after rounding. Eq. (7) itself
  gives raw sample SDs 0.2673 and 0.2623. The match motivates checking
  the mask and estimator. It does not uniquely identify them.
- Seven common positive detunings reveal differences for each of the
  three old tables. Keep the solid ED and dashed microcanonical series
  separate. The Fig. 4(b) zero-detuning abscissa is about 2.857. Substituting
  the Fig. 2(a) settings into Eq. (5) gives about 2.908. Check original
  settings before drawing conclusions about scaling.

## Reproduction and reuse

From this checkout use Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and
PyMuPDF 1.26.6. Supply the [author PDF](https://arxiv.org/pdf/1509.07712)
outside the checkout. The paper remains under its original terms.
The comparison and note are CC BY 4.0, the script MIT. The repository
does not include the manuscript. Run without Python optimization.

```sh
OPENBLAS_NUM_THREADS=1 python -I experiments/clos_figure_check.py "$AUTHOR_PDF" .
python -I tools/verify_notes.py 2026-12-18-comparison
```

Compare numbers within rounding. The signed manifest below binds exact
files, including the archived output of the analysis. The script pins the
external source files. The timestamp establishes existence of this note's
digest by the signed time and makes no claim about the date of the original
experiment. See [verification](../PROVENANCE.md#dfn-timestamp).

```sha256
fca39ddc96141d8f73edcbb4905fc020eed1965c2494d20e89620e5fe90dbd4a  experiments/clos_figure_check.py
a55e92501f787fc526be622a89ed1807567165ba92249962e205b5dc85c94a85  results/figures/Clos-2016-figure-comparison.pdf
70b00eec0585d5c367c6cef9e17cec50496227b6afd8a61c9f28b27af47f7850  results/figures/comparison.txt
```
