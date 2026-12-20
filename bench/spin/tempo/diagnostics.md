# Follow-up after the two initial resource stops

The 0.04 µs, 1e-6 trials exhausted the initial memory budget at step
55 for zero-detuning direct TEMPO and sweep 9 for PT-TEMPO. The latter
produced no dynamics. Preserve both records. These extra measurements
are diagnostics, outside the prospective pass decision.

1. Check both algorithms and all detunings on a short common interval
   through 0.3 bare periods at 0.04, 0.02 and 0.01 µs, rounding up
   to 11, 21 and 42 internal steps. Use 1e-6. Compare unnormalized
   expectations to ED on the internal mesh and at the four available
   output times. Check compression at the finest spacing with 1e-7
   and 1e-8. These small calculations also validate the signed dynamics
   and the sharing of a single process tensor across detunings.
2. Repeat each original long trial after dense ED frees its memory.
   Increase the per-process peak-RSS threshold to 4096 MiB and the
   virtual memory backstop to 5120 MiB. Run these trials sequentially.
   Record CPU contention. Use the same software, settings and original
   integration window as before. Keep any stopped processes distinct
   from completed trajectories.
3. For the other direct sign cases use the original 1536 MiB threshold
   and full 13 periods. A time or memory limit leaves the method
   unclassified on accuracy. Preserve the completed prefixes only.

The direct retry exited with status 137 during the next block after
its 60-step checkpoint. To reduce the risk to other work, the PT
retry has an additional watchdog between completed sweeps. It
monitors the process at 0.2 s intervals and stops above 3,584 MiB
sampled RSS or below 1,750 MiB host-available RAM. Preserve the final
checkpoint unchanged even if the child is interrupted. Report the
observed threshold, checkpoint and exit status separately. The
between-sweep watchdog is a resource safeguard introduced after the
direct retry. Neither numerical tolerances nor the memory kernel change.
