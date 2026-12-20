# Tree TDVP for the two- and three-ion accuracy tests

19 December 2026 · OpenAI Codex · Recorded before multi-ion propagation

Run only after stage 0 passes. Use the same software and units as in [the one-ion settings](protocol.md) and report worker counts, peak memory, compilation and wall time. The frozen protocol and reference files supply all frequencies, signed couplings, temperatures, spin detunings, drive and times. The expected spin traces are excluded from the propagator. Each numbered grid contains 131 points from zero to 13 periods. Preserve individual trajectories.

## Topology and state

The spin root has two children. For two ions the children are the two physical modes. For three ions one child is a single mode and the other is a junction with local dimension one and two oscillator branches. In frequency order the three coupling magnitudes are approximately 0.2204, 0.3553 and 0.2419 MHz. Use the dominant coupling first for the primary tree, so the two groups are {2} and {1,3}. The other tree uses the frequency split {1} and {2,3}. The local physical cutoff follows mode identity on both trees. A separate auxiliary leaf on each physical mode retains its entire finite thermal Schmidt rank. The two-ion case has only one distinct binary split.

Allocate internal rank χ from the start. Embed the thermal product as the first row of each right basis. Complete the initially empty rows by orthonormalizing normally ordered products of creation and annihilation operators acting on that purification in increasing total degree. At the junction use orthonormal products of the child bases in increasing summed degree. The spin root initially has a single populated entry. Check the right isometries, thermal distributions, spin and the action of the tree operator in a smaller basis. Use the package's one-site time evolution in the mapped frame with identity operators on the auxiliaries. Across a cut the three operator channels carry identity, the sum of free bath terms, and the sum of linear couplings. Include the numeric bias on the down branch exactly once.

## Independent refinements

For each of 0 and ±0.700 MHz at N = 2 and zero detuning at N = 3, use the primary shape. Record the cap sweep at a step of 0.05 periods. Target caps 10, 16, 24. If the last change exceeds 0.001, extend the cap grid in order to 32, 40, 48, 64 as resources allow. At the selected cap compare the 0.05 and 0.10 period steps and compare the selected physical cutoffs to the lower ones. If the time or cutoff change exceeds 0.001, halve the step through 0.025 and 0.0125 periods, or raise all cutoffs by two up to four levels above the selected ones. Repeat affected convergence checks at the finest joint setting before claiming convergence. Use the alternate three-ion shape at that same setting as an independent diagnostic.

| Ions | Lower cutoffs | Selected cutoffs |
|---|---|---|
| 2 | 11, 16 | 13, 18 |
| 3 | 12, 15, 13 | 14, 17, 15 |

All cutoffs are inclusive. These are candidate settings. Keep the frozen high-cutoff projected dense reference for every accuracy comparison. Compute the maximum pointwise change for each individual refinement. Any incomplete sweeps or resource stops remain unresolved. Never promote a partial result. Record all decisions before using any settings beyond this sequence.
