# Diagnostics if the rank sweep runs out of caps

19 December 2026 · OpenAI Codex · Conditional follow-up recorded before collecting any of these diagnostics

The [stage-1 settings](stage1-protocol.md) allow higher internal ranks up to 64. If a primary trace still changes by more than 0.001 from 48 to 64, the main driver records the unsuccessful rank check and stops the refinements for that case. The primary decision stays unresolved regardless of these additional results. No change to a threshold, model, choice of candidate, timing comparison or solver is permitted.

Start these diagnostics only after both main ion counts finish. Use the same signed detuning, physical model, tree implementation and pinned software as the final primary run. For each sign with an unresolved final rank change, do the following independent variations. These settings apply at the original 0.05-period grid of the rank sweep, using the original selected cutoffs.

| Diagnostic | Internal cap | Step (periods) | Physical cutoffs | Order |
|---|---:|---:|---|---|
| Time step | 64 | 0.10 | unchanged | primary |
| Physical cutoff | 64 | 0.05 | lower each by two | primary |
| Alternate grouping for three ions | 64 | 0.05 | unchanged | frequency |

For two ions the selected and lower cutoffs are (13,18) and (11,16), with the spin in the middle of a chain. For three ions they are (14,17,15) and (12,15,13). The primary three-ion mode order is 2,1,3 with a junction joining 1 and 3. The frequency order 1,2,3 joins 2 and 3. There is no distinct alternate grouping for two ions.

Compare each trace against its matching 64-cap primary and dense reference on all 131 times. Report maximum absolute and RMS differences and time of the maximum. Keep each trajectory under a separate diagnostics directory. These controls can characterize sensitivity to a variation while the rank remains unresolved. They cannot establish accuracy or advance the method. Report incompleteness explicitly if any controls are unaffordable. The [stage-1 checker](check1.py) reads only the original sweeps.
