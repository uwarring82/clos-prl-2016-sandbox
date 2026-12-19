# clos-prl-2016-sandbox
Sandbox for trying angles on the spin-boson numerics behind Clos et al., Phys. Rev. Lett. 117, 170401 (2016), DOI 10.1103/PhysRevLett.117.170401:
effective dimensionality and network views of the dynamics, quantum speed limits, and benchmarks of faster solvers against dense exact diagonalisation.
Small, readable notebooks and scripts; every result carries a provenance line (commit, parameters, run time).

## Interactive spin–mode explorer

[Download the standalone instrument](explorer/index.html) with the GitHub
download button, then open the saved HTML in a browser. Start with **Compare
revival** in the two-ion preset. At 2.95 and 3.00 periods the simulated spin
projections nearly coincide. The digitized numerical curve from Fig. 2(a)
is still rising at both times. All network values come from the simulation.

- Compare **Correlations** and **Entanglement**. Mode 2 leads by total
  mutual information while mode 1 leads by logarithmic negativity in the
  bare spin–Fock partition. The spin versus all modes is a bipartition.
- Switch to **Currents**. Near the simulated peak at 2.977 periods, the
  carrier and transitions changing only mode 2 almost cancel. The arrows
  represent contributions to spin-up probability.
- Treat the three-ion browser model at cutoff 6 as qualitative. Weak links
  and currents are sensitive to truncation. MI spoke counts measure
  evenness. Their value as predictors of equilibration remains open.

[Guide and export conventions](explorer/README.md) ·
[Review of the original branch](notes/2026-12-19-review.md) ·
[Corrections and verification](notes/2026-12-19-explorer.md)

## Repository layout

- `numerics/`: pinned copy of the reproduction code (see PROVENANCE.md). Accuracy reference for benchmarks: dense ED, not the paper.
- [Frozen two-ion prediction](notes/2026-12-19-spin-result.md) · Adding the early information ratio reduced held-out error by 1.13%, below the prespecified threshold. [Plan](notes/2026-12-19-spin-plan.md) · [Forecasts](notes/2026-12-19-spin-lock.md) · [Handoff](notes/2026-12-19-spin-handoff.md)
- [Spin–mode correlation network](notes/spin-mode-network.md) · A thought experiment on what a time-dependent graph can reveal during a spin revival.
- `notes/`: plans and brainstorms. `experiments/`, `bench/`: new work.
- Source project: "clos-prl-2016" on the University of Freiburg GitLab (sign-in required).

Code: MIT. Text and figures: CC BY 4.0 (see LICENSE and LICENSE-text). Cite via CITATION.cff. AI assistance is stated in PROVENANCE.md.

## Disclaimers
- Exploratory sandbox, **not peer reviewed**; results are scratch runs on one laptop unless marked otherwise.
- New results here are regression pins and benchmarks against dense exact diagonalisation, **not** agreement with the paper. The nominal N=1 baseline differs from the 2015 numerical archive by 0.09466 RMS. A [retrospective replay](https://github.com/uwarring82/clos-prl-2016-sandbox/pull/2) matches the 201 points with a finite oscillator at cutoff 10 and inferred settings. The original invocation remains unidentified.
- The anchor data below come from Clos et al., Phys. Rev. Lett. 117, 170401 (2016), DOI 10.1103/PhysRevLett.117.170401, and the group's 2014-2016 work. Cite the paper, not this repository, for them.
- Not included: the measured Fig. 3 points, the group's raw measurement archive, and any unpublished material.

## Anchor data (numerics/params/ref/)
| File | Year | Figure | Kind | Source |
|---|---|---|---|---|
| 1ion_wz0_exp.dat | 2014-15 | Fig. 2, N=1, wz=0 | measured (time [inferred: Rabi periods], sigma_z, error) | experiment of the PRL (group data) |
| 1ion_wz0_num_nc20.dat | 2015 | Fig. 2, N=1, wz=0 | numerical (time, sigma_z), nc=20 | group numerics of 2015 |
| old_1ion_nums.txt | 2015-16 | Fig. 3 window statistics, N=1 | numerical (wz, mean, fluctuation) | group numerics of 2015/16 |
| old_2ion_nums.txt | 2015-16 | same, N=2 | numerical | group numerics of 2015/16 |
| old_3ion_nums.txt | 2015-16 | same, N=3 | numerical | group numerics of 2015/16 |
Columns of the old_* files are omega_z (MHz), mean mu, fluctuation delta, as read by numerics/stats_clos.py. The numbers are used as reference values only.

## Licences
- Code: MIT, see [LICENSE](LICENSE).
- Text, figures and the anchor data files: CC BY 4.0, see [LICENSE-text](LICENSE-text). The underlying publication retains its own terms. See [the reference-line provenance](explorer/FIGURE.md) for the scope of the digitized comparison.
