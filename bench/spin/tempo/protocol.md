# Full-memory TEMPO and PT-TEMPO for stage 0

Frozen before evaluating the first OQuPy trace, 19 December 2026.
Use the [signed protocol](../../../notes/2026-12-19-spin-benchmark-plan.md)
and one thread per process. Use OQuPy 0.5.0 with NumPy 1.26.4,
SciPy 1.15.3 and TensorNetwork 0.4.3. Keep the entire undamped
history with no frequency broadening. Couple through the down
projector and include the positive down-branch shift at both signs.
Integrate the single line analytically on the same triangles and
squares as CustomCorrelations. Check those integrals against its
numerical quadrature first.

For each of direct TEMPO and PT-TEMPO, start at 0.04 µs and 1e-6,
then use 0.02 and 0.01 µs at 1e-6, followed by 1e-7 and 1e-8 at
0.01 µs. Confirm the final step refinement at the tightest tolerance,
halving again if needed. Start PT-TEMPO on the entire 14.7-period
interval and share the completed tensor across all three detunings.
The signed direct runs need 13 periods, zero needs 14.7. Each end
time is rounded up to the next internal mesh point. Interpolate
linearly with no extrapolation and preserve the original trace norm.

Run direct zero and the full process tensor first. For a method
that exhausts available resources at the coarsest setting, report
the limit and the completed prefix, if any. Record shorter diagnostic
windows separately. No partial trajectory can pass the 131-point
gate. A partial PT construction yields no trajectory. Monitor
resident memory after each completed update, recording the largest
temporal bond after compression. To protect concurrent calculations,
stop at 1,536 MiB peak RSS per process with a 2,560 MiB address-space
backstop, or after 7,200 s per run. These are local execution limits.
A resource stop leaves accuracy unresolved. Any higher-memory replay
must report its changed limits. Save raw spin expectations and the
resource history. No outcome-based cutoff of bath memory is allowed.
