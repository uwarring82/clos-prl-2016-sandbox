# clos-prl-2016-sandbox
Sandbox for trying angles on the spin-boson numerics behind Clos et al., Phys. Rev. Lett. 117, 170401 (2016), DOI 10.1103/PhysRevLett.117.170401:
effective dimensionality and network views of the dynamics, quantum speed limits, and benchmarks of faster solvers against dense exact diagonalisation.
Small, readable notebooks and scripts; every result carries a provenance line (commit, parameters, run time).

## Interactive spin–mode explorer

Download [the standalone HTML](explorer/index.html) with the GitHub download
button and open the saved file in a browser. Start with **Compare revival**
and toggle **Probability currents**. At the same instant, compare
**Correlations** with **Entanglement**. The modes switch rank when
the edge weight changes from mutual information to logarithmic negativity
at three periods in the two-ion preset. See the [calculation and its
limits](notes/2026-12-18-entanglement.md). The orange reference follows the
numerical lines in Fig. 2(a). The movable network uses a separate simulation.
The [local guide](explorer/README.md) covers parameter changes for one to
three ions, exports and the higher-cutoff calculation.

## Repository layout

- `numerics/`: pinned copy of the reproduction code (see PROVENANCE.md). Accuracy reference for benchmarks: dense ED, not the paper.
- [Frozen two-ion prediction](notes/2026-12-19-spin-result.md) · Adding the early information ratio reduced held-out error by 1.13%, below the prespecified threshold. [Plan](notes/2026-12-19-spin-plan.md) · [Forecasts](notes/2026-12-19-spin-lock.md) · [Handoff](notes/2026-12-19-spin-handoff.md)
- [Spin–mode correlation network](notes/spin-mode-network.md) · A thought experiment on what a time-dependent graph can reveal during a spin revival.
- `notes/`: plans and brainstorms. `experiments/`, `bench/`: new work.
- Source project: "clos-prl-2016" on the University of Freiburg GitLab (sign-in required).

Code: MIT. Text and figures: CC BY 4.0 (see LICENSE and LICENSE-text). Cite via CITATION.cff. AI assistance is stated in PROVENANCE.md.

## Disclaimers
- Exploratory sandbox, **not peer reviewed**; results are scratch runs on one laptop unless marked otherwise.
- New results here are regression pins and benchmarks against dense exact diagonalisation, **not** agreement with the paper. The N=1 Fig. 2 residual against the 2015 numerics (about 0.095 rms) is unexplained.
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
- Text, figures and the anchor data files: CC BY 4.0, see [LICENSE-text](LICENSE-text). The underlying publication keeps its own copyright and licence.
