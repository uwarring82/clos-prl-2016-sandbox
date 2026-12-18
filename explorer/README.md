# Spin–mode dynamics

**Open [index.html](index.html) locally.** Use the file download button on
GitHub. The single HTML contains the reference curves, cached simulations
and solver. It makes no network requests when you use the instrument.
The paper links in Methods open external pages only when selected.
An optional local launch from the repository root is
`python -m http.server 8026 --bind 127.0.0.1 --directory explorer`.
Open the loopback address on that computer in a browser.

## First comparison

1. Select **2 ions** and **Compare revival**. The pin is at 2.95 bare
   periods and the cursor is at 3.00. These grid points nearly coincide in
   spin polarization. The numbers in brown belong to the pin.
2. Select **Probability currents**. The net spin-up probability current
   changes sign. Compare the carrier with the mode 2 contribution. A
   joint flip appears once under the full set of changed modes.
3. **Swap times** interchanges the pin and cursor. Drag the plot, step with
   arrow keys, use the slider or play. The cursor snaps to samples. Pinning
   preserves a second time within the same simulation.
4. Switch to **Correlations** to compare spokes, outer arcs, the effective
   number of correlated modes and spin information shared with all modes.
   The central number is the spin projection. The gold ring is the spin-up
   probability. [Definitions and counterexample](../notes/spin-mode-network.md).

The green curve comes from the model. The orange dashed curve follows
the [digitized ED artwork](FIGURE.md) in the author's version of
[Fig. 2(a)](https://arxiv.org/pdf/1509.07712#page=3). Each ion count has
a fixed reference from 0 to 13 periods. Spin measurements cannot determine
the individual edges or currents. Both depend on the assumed joint state.

## Model controls and limits

The default simulation uses the [Table III](https://arxiv.org/pdf/1509.07712#page=12)
central values at zero detuning, a spin-up convention to match the plotted
initial projection and the equal-mass, end-ion approximation. Frequencies
are ordinary MHz. The plotted clock uses the selected model drive.

| Ions | Axial fundamental | Drive | Mean occupation by mode | Browser preset cutoff | Table II cutoff |
|---|---:|---:|---|---:|---:|
| 1 | 0.724 | 0.73 | 0.8 | 20 | 20 |
| 2 | 0.707 | 0.95 | 0.3, 1.0 | 20 | 20 |
| 3 | 0.707 | 1.28 | 0.6, 1.1, 0.9 | 6 | 11 |

**Parameters** edits the drive, signed detuning, spin orientation, duration,
number of samples, common inclusive cutoff, and each mode's frequency,
signed Lamb–Dicke factor and thermal occupation independently. **Rebuild
from mode 1** restores the equal-mass ratios using the current first mode
as anchor. Varying the confinement with fixed optical geometry also
requires adjusting its Lamb–Dicke factor. Presets assume a single-ion
scale of 0.54 before mode amplitudes are applied.

**Run model** replaces the run. Selecting an ion count restores that
preset. The standalone worker supports cutoffs 1–50, 1–20 and 1–6
respectively. It evaluates a spectral spin trace first, then computes
reduced states and currents at the requested samples. Large custom
runs can take seconds per sample. **Quick cutoff** explicitly reduces
the dimension. Check retained population and repeat with a higher cutoff
before interpreting changes. **Export** can request all samples, including
those that have yet to be visited. Changing runs cancels the worker.

Use **Run JSON** for the configuration, model trace, selected and pinned
indices, and available snapshots. Missing frames are null. Pair order is
spin–mode first, followed by mode pairs in increasing index order. Current
index zero is the carrier. Bit j−1 denotes a change in mode j. **Trace CSV**
includes the reference at matching normalized times, blank after 13.
**Network SVG** records the current graph.

## Optional three-ion calculation at the paper's cutoff

Install Python 3.12 with NumPy and SciPy. In the repository root run

```sh
OPENBLAS_NUM_THREADS=2 python -I explorer/highcut.py three.html --nc 11 --steps 261
```

This produces a separate standalone HTML that opens on the batch run.
For custom inputs add `--input run.json` with an exported JSON file.
The output path must be new. A three-ion cutoff of 11 has dimension
3,456. Each complex dense matrix needs about 182 MiB. Allow several GiB
of memory and substantial runtime. Use a short grid for a functional check.
After entering a batch file the ordinary live controls retain the browser
cutoff limits. Reload the file to return to the batch. The [four-time
comparison](three-check.json) tests 11 against the interactive preset.
It does not certify the full trace.

## Build and verification

Run from the root with Python, SciPy, NumPy and Node. The browser test
also needs the Python Playwright package and its Firefox executable.
Set `FIREFOX_BIN` only if you have a separate Playwright Firefox installation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I explorer/build.py check.html
cmp check.html explorer/index.html
node --test explorer/eigen.test.js explorer/hermitian.test.js
python -I explorer/test_reference.py
python -I explorer/highcut.py --self-test
python -I explorer/check_ui.py
python -I explorer/convergence.py > cutoff-check.json
python -I explorer/check_three.py > three-replay.json
```

To regenerate the three cached runs in a clean working copy, use
`python -I explorer/presets.py` followed by `python -I explorer/build.py`.
Floating-point results can vary across BLAS libraries. The test suite
compares values with a tolerance. For the independent figure extraction
see [the calibration note](FIGURE.md). The [laboratory note](../notes/2026-12-18-network.md)
records the scientific checks and limitations.

OpenAI Codex prepared this exploratory implementation and documentation
on 18 December 2026 for human review. See the repository licences and
[provenance](../PROVENANCE.md). Cite Clos et al. for the underlying work.
