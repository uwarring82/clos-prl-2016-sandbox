# Fig. 2(a) numerical reference

The comparison curve comes from the **red exact-diagonalization line**
in [Clos et al., arXiv:1509.07712v2, page 3](https://arxiv.org/pdf/1509.07712#page=3),
corresponding to [Phys. Rev. Lett. 117, 170401 (2016)](https://doi.org/10.1103/PhysRevLett.117.170401).
The caption identifies the dots as measurements. Those dots and their
uncertainties are excluded. The numerical line supplies no density matrix,
correlations or probability currents. All such quantities belong to the
separate simulation. Changing its inputs leaves the reference fixed.

## Reproduce the overlay

From the repository root with Python 3.12 and PyMuPDF 1.26.6 installed,
use a local copy of the [authors' PDF](https://arxiv.org/pdf/1509.07712).
The extractor checks its SHA-256 before reading the artwork.

```sh
python explorer/extract.py 1509.07712.pdf --out replay.json
cmp explorer/figure.json replay.json
```

- PDF SHA-256 `0dd7df622db29577dfcc9575e295ad694bf357c0a8fb9a81bd69ef74afb23e51`
- JSON SHA-256 `faa088eca96408b1378e5fc0eea128b0fa2d2273f4200807423f55e9929cc4b5`

[figure.json](figure.json) maps each ion count to a sequence of
$[t/\tau_S,\langle\sigma_z\rangle]$ pairs, with $\tau_S=2\pi/\Omega$.
The times are **nonuniform**. Compare the reference at equal normalized
time, using linear interpolation between adjacent pairs and leaving times
beyond 13 periods blank.

## Calibration and checks

The left column is the zero-detuning series. Row assignment follows the
caption's increasing ion count and the order of the five traces, with the
bottom row lacking an ED line. The first three rows start at positive
unit spin. Following the sandbox figure check, [extract.py](extract.py)
uses each row's own frame to map left and right to 0 and 13 periods,
and top and bottom to +1 and −1. The displayed time ticks through 12,
the central spin tick and the uniform spacing of the original path knots
provide internal checks. No fit to a new simulation enters the mapping.

| Ions | PDF drawing, frame (zero-based) | Original knots inside frame | Overlay samples | Max time tick residual | Absolute spin zero residual |
|---|---|---|---|---|---|
| 1 | 1, 364 | 177 | 1,416 | 0.000047 | 0 |
| 2 | 925, 1304 | 189 | 1,511 | 0.000046 | 0.000029 |
| 3 | 1893, 2274 | 188 | 1,502 | 0.000062 | 0.000030 |

Each path contains 200 cubic Bézier segments before clipping. Eight
equal subdivisions in the Bézier parameter preserve each original knot.
The final segment is clipped at 13 periods by bisection. The extra samples
describe the shape selected by the original plotting software. They do
not increase the physical time resolution.

For each subsegment, the residual from its endpoint chord is a cubic
whose control values are the vertical offsets of the two interior controls
and zeros at the endpoints. Its magnitude is bounded by the largest
absolute control offset, below 0.00104 in spin units. Rounding both
coordinates to seven decimals adds less than 0.00000033 by the checked
slope bound of 5.4. These are geometric bounds relative to the calibrated
vector artwork. They say nothing about experimental uncertainty, the
simulation error or differences from the final typeset figure.

As a separate check, matching the first 177 original one-ion knots in
order to the [archived trace](../numerics/params/ref/1ion_wz0_num_nc20.dat)
gives an RMS spin difference of approximately $2.88\times10^{-5}$.
No corresponding raw trace was used for two or three ions.

OpenAI Codex prepared this extraction on 18 December 2026. Cite the
paper for the underlying numerical curves. The source publication
retains its own copyright and licence.

## Use and redistribution

The comparison data in `figure.json` and the copy in the standalone
HTML derive from the authors’ vector artwork. This repository makes
no independent licence grant covering the source artwork. Cite the
authors and retain the extraction provenance. Confirmation of any
separate terms for redistribution of those derived curves remains open.
The original solver caches do not use the artwork for propagation.
