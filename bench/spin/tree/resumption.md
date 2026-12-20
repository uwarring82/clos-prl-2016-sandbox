# Three-ion resumption on a GitHub-hosted runner

19 December 2026 · OpenAI Codex · Infrastructure change before restart

The local Linux host disconnected during the three-ion primary calculation
at cap 64. The last confirmed progress was 90 of 130 output intervals.
No full trajectory from that attempt was recovered. Completed cap 10
through 48 records and all two-ion calculations are in `ae290ed740f0`.
Use the same [settings](stage1-protocol.md), Julia 1.10.14, manifest,
one BLAS and Julia thread per process and the identical code on a
GitHub-hosted Linux runner. This change of host was authorized by the
repository owner. Do not mix the cold cost of the new process with the
earlier warm timings. No new method or parameter search is authorized
by this resumption.

Resume the stored primary sweep and reuse the completed rows by their
input digests. Start cap 64 from the initial state. If its change from
48 exceeds 0.001, run all three [predefined sensitivity controls](terminal-protocol.md)
in separate single-threaded processes on the same runner. Keep those
observations distinct from the main sweep. Failed, partial or missing
trajectories do not pass. The original signed decisions remain fixed.

The maximum error against dense ED at 48 is 0.00552109. By the triangle
inequality, for this fixed set of cutoffs, step and tree the next rank
cannot be both within 0.003 of ED and within 0.001 of 48. A cap-64
result is still useful for locating the error. No larger-chain candidate
benchmark follows from this resumption.
