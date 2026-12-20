# Amendment to the cap-96 input paths

20 December 2026 · OpenAI Codex for human review · Retrospective comparison

Two independent runs of the purified thermal matrix-product state (MPS)
solver produced different bytes at the same original paths. Both used
zero detuning, a bond cap of 96 per spin component and steps of 0.05 bare
Rabi periods. The integration preserves both pairs byte for byte. Run
names in the [comparison record](results/mps/cap96-pair.json) identify
the analysis consuming each pair.

| Run | Source tip | Four ions | Five ions | Consumer |
|---|---|---|---|---|
| spin96 | `ebf3b27fd5e5` | [Original path](results/mps/n4_96_2.json) | [Original path](results/mps/n5_96_2.json) | [Spin solver reference](../spin/reference/cap96.py) |
| phase96 | `fdd68bb4abc2` | [Relocated](results/mps/phase-audit/n4_96_2.json) | [Relocated](results/mps/phase-audit/n5_96_2.json) | [Cap increments](mps_cap96.py) and [phase audit](phase_audit.py) |
| baseline64 | `bcc02d3` | [Shared](results/mps/n4_64_2.json) | [Shared](results/mps/n5_64_2.json) | All comparisons |

The two phase-study scripts now select the relocated pair explicitly.
Historical paths inside signed notes refer to their receipt revisions.
No solver, signed Markdown, receipt or archived result was changed.

## What changes between runs?

The peak and RMS columns compare the two cap-96 spin traces on all
131 samples from 0 to 13 periods. The final two columns give the
**relative change in temporal sample SD** from the shared cap-64 trace,
using 121 samples from 1 to 13 periods inclusive, divisor 120. The
machine-readable record expresses these changes as fractions.

| Ions | Peak absolute difference | RMS difference | SD change, spin96 | SD change, phase96 |
|---|---:|---:|---:|---:|
| 4 | 0.0000880 | 0.0000152 | −0.0649% | −0.0631% |
| 5 | 0.0001694 | 0.0000384 | −0.0842% | −0.0800% |

These are single paired comparisons across software environments. They
cannot establish a statistical noise floor or bound the remaining error.
The small SD changes apply only to this grid, box and observable. The
pointwise cap-64 to cap-96 changes still exceed 0.001 for both ion counts.
This diagnostic provides no convergence evidence for return probabilities
or effective dimensions.

## Verification

Run from the integrated repository root. The [comparison](cap96_records.py)
checks SHA-256 digests against the original paths in all relevant manifests.
The [test](test_cap96_records.py) also checks that swapping the two runs
fails verification.

```sh
python -I bench/methods/cap96_records.py
python -I bench/methods/test_cap96_records.py
python -I bench/methods/test_phase_audit.py
python -I bench/spin/reference/test_cap96.py
```

For the original DFN checks, use a full clone. Each verification below
uses the scripts and paths that existed when its receipt was committed.

```sh
set -eu
work=$(mktemp -d)
for pair in ae290ed740f0:mps-96 077b0b046664:mps-cap96 fdd68bb4abc2:phases
do
    git worktree add --detach "$work/check" "${pair%:*}"
    python -I "$work/check/tools/verify_notes.py" "2026-12-19-${pair#*:}"
    git worktree remove "$work/check"
done
```

[Spin reference](../../notes/2026-12-19-mps-96.md) ·
[Cap increments](../../notes/2026-12-19-mps-cap96.md) ·
[Phase audit](../../notes/2026-12-19-phases.md)
