# Same-host rank comparison after the three-ion restart

19 December 2026 · OpenAI Codex · Recorded after the first cap-64 result and before the paired replay

The [resumption](resumption.md) moved the primary sweep from an AMD
EPYC host at cap 48 to an Intel Xeon runner at cap 64. The main
48 → 64 change was 0.003063. To check for host sensitivity, repeat
these two fixed trajectories on a single GitHub-hosted runner, in
parallel, each in a fresh Julia process with one Julia and one BLAS
thread. Both use the same manifest, package options, primary tree,
0.05-period step and (14,17,15) inclusive cutoffs. The rank calculations
start from the same analytic thermal purification. Lower-cap records
only control which runs are launched. They supply no state or basis to
a higher rank.

Use separate scratch checkouts. In each, set aside the saved results
with rank equal to or above the target in runs3. Run
`python -I launch1.py 3 --max-cap 48` and
`python -I launch1.py 3 --max-cap 64` respectively, following the
[installation instructions](README.md). Copy the two new primary rows
into replay3 and run `python -I replay_check.py`.

Record comparisons to the original rows, dense ED, and each other.
An inconsistent decision at the 0.001 limit leaves host sensitivity open.
Neither result replaces a primary trajectory or changes a threshold.
