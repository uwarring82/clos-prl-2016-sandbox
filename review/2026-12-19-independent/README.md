# Independent review of `concept/spin-mode-network` (19 December 2026)

Claude (Anthropic) wrote these files while reviewing the explorer branch at
`7309e8d3ace753c699ea6ed834665cefe38870d7`, before PRs #17 and #18 were merged.
They were kept outside the repository during the review and are archived here
unchanged except for repository-relative paths. `review.md` is the review
itself, exported from Claude Docs; its preface lists the statements that later
notes corrected.

Nothing here imports repository code: `indep.py` is a separate solver
(closed-form Laguerre displacement elements, own partial trace and transpose,
finite-difference current check, polaron transform). Scripts that compare with
the branch read its cached JSON and `explorer/figure.json`.

## Running

The comparisons refer to the explorer files as they were at `7309e8d`. Run from
the root of a checkout of that commit, without `-I` (the scripts import
`indep.py` from their own folder); outputs are written to the current directory.

```sh
git worktree add ../review-7309e8d 7309e8d && cd ../review-7309e8d
R=<this repository>/review/2026-12-19-independent
python3 $R/t1.py            # reproduce the branch's two-ion tables
python3 $R/fitN2.py         # writes fitN2.npy, needed by obs12.py and obs2.py
```

Python 3.13, NumPy 2.5.3, SciPy 1.18.1, two CPU cores.

| Script | Supports | Output here |
|---|---|---|
| `indep.py` | independent solver used by all others | library |
| `t1.py` | reproduction of the branch tables at samples 59, 60 | stdout |
| `fitN1.py`, `fitN1b.py`, `fitN2.py` | model against digitised Fig. 2(a); nearby-parameter fits | `fitN2.npy` |
| `conv23.py` | end-ion against COM-normalised Lamb–Dicke convention | `trace_*.npy` |
| `p4test.py` | archived fourth-order displacement against Fig. 2(a) | `p4test.json` |
| `obs12.py` | Observation 1: MI, LN, one-way discord, dephased MI, occupation variants | `obs1.json` |
| `obs2.py` | Observation 2: cutoffs, order-resolved currents, turning point, 200-draw Monte Carlo | `obs2.json`, `mc_obs2.npy` |
| `obs3.py` | Observation 3: three-ion pairwise and collective LN, cutoffs 6–14 | `obs3_*.json`, `obs3_hi.log`, `obs3.png` |
| `frame.py` | lab against polaron frame (projected, not unitary, transform) | `frame.json` |
| `ef_check.py` | formation bounds against Wootters on random two-qubit states | stdout |
| `deff_scan.py` | D_eff against time-averaged N_corr, W/I, spin entropy | `deff_scan.json` |

LN values near −10⁻⁸ in `obs3_*` are the trace deficit from dropping initial
Fock states with weight below 10⁻¹⁰; read them as zero. `frame.py` builds the
polaron transform from projected displacements, which are not exactly unitary;
a unitary truncated transform gives spin–mode 1 negativity 3.03×10⁻⁷ instead of 0.

The draft Pages workflow delivered with the consolidation plan is superseded by
`.github/workflows/pages.yml` and `tools/build_pages.py` on `main`.
