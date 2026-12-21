# Five-ion handoff · Paused before sampling

21 December 2026 · OpenAI Codex for human review · `plan/five-ion-relaxation`

**No production run has started.** At the pause there are 0 of 84 checkpoints, no score and no queued study jobs. The optional four-ion calibration at 64 draws is also unstarted. The next decision is where to run the five-ion grid. Leave both studies paused until the maintainer resumes them.

The [frozen protocol](2026-12-21-five-plan.md) asks whether spin variance declines in **both 21–25 and 45–49** relative to 9–13 at seven detunings. The same paths give the 12-period mixed purity. The protocol was committed at `d7087db`. Revision `41c60c76a13a` contains the verified DFN receipt issued at 09:09:10 UTC on 21 December, covering the protocol and its 28 file hashes. This handoff changes no decision rule.

## Choose a persistent host

The [archived budget](../results/five_ions/budget.json) projects 116 worker-hours. The reported workspace timing used a few steps with an unphased vector at an off-grid detuning. It suggested about 13 minutes per main-box trajectory and about 130 core-hours overall. No frozen phase stream was touched. Both figures are estimates. At two cores, roughly 58–65 hours exceeded the session lifetime.

| Route | What the next worker needs |
|---|---|
| Cluster | The maintainer connects the login node. Use the scheduler for disjoint parts and retain checkpoints and logs on persistent storage. |
| GitHub Actions | Obtain explicit approval for the compute budget before adding a one-use matrix. Collect one checkpoint per part, preserve logs and validate the assembled grid. Ordinary CI only checks the five-ion plan and fixtures. |
| Dedicated machine | On eight comparable workers allow roughly 14½–16¼ hours plus overhead. Run the driver from a persistent checkout. |

## Resume without changing the experiment

1. Check the remote for a newer handoff, results branch or saved parts before starting. For a first run, branch from the verified `plan/five-ion-relaxation` tip. Run the [preflight checks](../HANDOFF.md#preflight-only) on the chosen host. Stop if the receipt, budget or tests fail.
2. Follow the [execution commands](../HANDOFF.md#run-and-audit) on the results branch. The [driver](../experiments/five_ions/run.py) writes eight draws per part. Each detuning has eight main parts and two each for low and bridge. The controls share phases with the first 16 main draws. Retain all 672 trajectories and all attempt logs.
3. On interruption, rerun with the same indices and output directory. The driver validates and skips completed parts. Investigate any invalid checkpoint before repair. **No interim scoring.** Keep logs and the score outside the parts directory.
4. After all 84 parts validate, commit the score before an independent reconstruction at 200 kHz. Report actual end times, box sensitivities, signed intervals and all seven outcomes. DFN-timestamp and verify the result note, then prepare a draft results PR against the protocol branch.

## Separate question about coverage

The [benchmark](2026-12-21-low-signal-results.md) tested spin variances and paired changes at **16 draws**. Its [64-draw cohorts](2026-12-21-low-signal-plan.md#fixed-cohorts) tested mixed purity in two and three ions. **Spin coverage at 64 draws remains uncalibrated even at four ions.** For 64 draws in a four-period window of the main box, the Hoeffding term alone is about 0.308. It serves only as a fallback upper bound.

If pursued, freeze a separate calibration with fresh independent batches against the four-ion ED traces, including weak and zero signals. Combining four archived 16-draw summaries loses the cross-batch products needed for the [variance estimator](../experiments/low_signal/spin.py). A four-ion check would still leave five-ion coverage unknown.
