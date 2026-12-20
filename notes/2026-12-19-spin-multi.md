# Julia tree evolution through the first branching test

19 December 2026 · OpenAI Codex · Stage 1 · For human review

**Two ions passed at all three detunings. The three-ion primary tree reached the accuracy target but missed the refinement limit.** Grouping modes 2 and 3 together reduced the largest error to 0.000714 in a single diagnostic. This grouping still needs its own refinement study. No candidate advanced to the four- and five-ion comparison or the cost and stress scan.

The [prospective protocol](2026-12-19-spin-benchmark-plan.md) fixes the maximum absolute discrepancy in the spin expectation at 0.003 and the maximum change in each individual refinement at 0.001. Both limits apply to all 131 samples through 13 bare Rabi periods. The [one-ion note](2026-12-19-spin-one.md) records why Julia was the only candidate to advance. The data and scripts for this note are archived at `3ac282ede117`.

## Two ions

The spin connected to two oscillators and their auxiliary leaves is still a chain. All 24 trajectories were evaluated with the Julia tree implementation. Each signed case used the cap sequence 10, 16, 24, 32, 40 and 48. At 48 the selected cutoffs were (13,18) inclusive and the step was 0.05 periods. The independent lower cutoffs were (11,16) and the larger step was 0.10 periods.

| Detuning (MHz) | Max vs ED | RMS vs ED | Peak period | Cap 40 → 48 | Step change | Cutoff change |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.000185 | 0.000048 | 12.9 | 0.000620 | 0.000146 | 0.000146 |
| +0.700 | 0.000183 | 0.000057 | 12.7 | 0.000753 | 0.000162 | 0.000678 |
| −0.700 | 0.000223 | 0.000057 | 11.0 | 0.000564 | 0.000170 | 0.000276 |

The dense reference at cutoff 22 changed by at most 0.000029 from cutoff 16. The sign difference at one period was −0.681724 in ED and −0.681715 in Julia. The largest error in that difference was 0.000371. See [the full result](../bench/spin/tree/two-ions.md), [paired data](../bench/spin/tree/paired2.json) and [convergence by cap](../bench/spin/tree/two-ions.png).

![Two-ion traces, signed difference and residuals](../bench/spin/tree/paired2.png)

## Three ions

The first degree-three junction joins two modes behind one branch of the spin root. The [primary tree](../bench/spin/tree/stage1-protocol.md) keeps the strongest coupling, mode 2, on its own and groups modes 1 and 3. Frequencies are indexed from 1 in increasing order. The selected inclusive cutoffs (14,17,15) omit 0.0000156 of the initial thermal probability. The reference uses projected lab-frame ED, with all cutoffs raised from 13 to 14. Its maximum change was 0.000196 at 5.3 periods.

![Three-ion trace against ED and the signed residual](../bench/spin/tree/paired3.png)

| Cap | Maximum vs ED | RMS vs ED | Peak period | Maximum change from previous cap |
|---:|---:|---:|---:|---:|
| 10 | 0.136300 | 0.048877 | 12.0 | — |
| 16 | 0.038898 | 0.011015 | 12.5 | 0.132684 |
| 24 | 0.026553 | 0.007017 | 12.5 | 0.024488 |
| 32 | 0.016356 | 0.003856 | 12.3 | 0.024677 |
| 40 | 0.004920 | 0.001620 | 9.6 | 0.011700 |
| 48 | 0.005521 | 0.001212 | 10.7 | 0.006150 |
| 64 | 0.002558 | 0.000551 | 10.7 | 0.003063 |

Through 6.5 periods the maximum error at cap 64 was 0.000231. Its value at 10.7 periods determines the full-window score. The maximum rank change occurred at 11.1 periods. The rank sequence is complete. The [primary report](../bench/spin/tree/report3.json) says `incomplete` because the driver stopped before the other primary refinements when it reached the rank ceiling. The [paired trace](../bench/spin/tree/paired3.json) preserves that estimate. The following controls are stored separately and do not enter the pass decision.

![Rank sensitivity, dense errors and runtimes with the change of host distinguished](../bench/spin/tree/three-ions.png)

## Which change matters?

At cap 64, vary one parameter at a time from the primary tree. The [diagnostic protocol](../bench/spin/tree/terminal-protocol.md) was committed before these runs. Each difference below is an absolute maximum over the same 131 samples.

| Single change | Max vs primary | Peak period of change | Max vs ED | RMS vs ED |
|---|---:|---:|---:|---:|
| Step 0.05 → 0.10 periods | 0.001348 | 12.3 | 0.002245 | 0.000575 |
| Cutoffs (14,17,15) → (12,15,13) | 0.000701 | 11.0 | 0.002316 | 0.000534 |
| Group (2,3) instead of (1,3) | 0.002409 | 10.7 | 0.000714 | 0.000151 |

![Independent changes to the three-ion calculation at the last rank](../bench/spin/tree/controls3.png)

The measured cutoff sensitivity was below 0.001. Both the step and rank changes exceeded it. The coarser step reduced the maximum ED discrepancy slightly while increasing its RMS. Matching the reference more closely at one setting cannot establish convergence. The alternate grouping gave a 3.58-fold smaller peak discrepancy and a 3.66-fold smaller RMS discrepancy. Its difference from the primary tree peaked where the primary error was largest. This result gives a specific next test. Fix the grouping (2,3) in advance and repeat the independent rank, step and cutoff checks before extrapolating to larger chains.

## Execution and provenance

All TDVP runs used Julia 1.10.14, MPSDynamics.jl 1.2.1, the [pinned environment](../bench/spin/tree/Manifest.toml), one Julia thread and one BLAS thread per worker. The two-ion sweep and three-ion ranks through 48 ran on a shared AMD EPYC 9V74 cloud host. The two-ion sweep took 1,687 s including about 123 s of compilation after package preparation. The final warm traces took 116–122 s. The three-ion process took 2,193 s through rank 48, including 114 s of compilation.

The local machine disconnected during cap 64. Its last confirmed progress was 90 of 130 output intervals. No partial observation entered the scores. The authorized [GitHub Actions restart](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50539471208) used the same saved lower-rank rows and restarted cap 64 from the initial state on an Intel Xeon 6975P-C. It took 1,259 s including 66 s of compilation after package preparation. Peak resident memory was 2,137 MiB. The three controls ran concurrently in separate processes on that same runner. Their elapsed times including startup were 1,089 s for the step, 1,440 s for the cutoffs and 1,697 s for the grouping. The highest process peak was 2,306 MiB. These timings mix cold and warm starts, different concurrent loads and two processors. They do not establish a speed ratio.

### Same-host rank replay

Because the original rank increment crossed hosts, a [separate job](https://github.com/uwarring82/clos-prl-2016-sandbox/actions/runs/50542309563) replayed both ranks on a single AMD EPYC 7763 runner. Each used its own process. The [replay definition](../bench/spin/tree/replay3.md) was fixed after the primary result and before this repeat. See [the replay scores](../bench/spin/tree/replay3/summary.json) and [hosted job records](../bench/spin/tree/hosted.json). The archived trajectories passed both the artifact and individual SHA-256 checks.

| Cap | Replay vs ED, maximum | Replay vs original, maximum | Replay wall time (s) | Compilation (s) |
|---:|---:|---:|---:|---:|
| 48 | 0.003796 | 0.001948 | 836 | 91 |
| 64 | 0.002002 | 0.000773 | 1,708 | 92 |

The [paired replay](../bench/spin/tree/replay_check.py) gave a maximum rank change of **0.002341** at 12.3 periods and an RMS change of 0.000832. Both the original comparison and the replay therefore miss the 0.001 rank limit. The fixed-cap difference at 48 is itself above the limit. The precise values vary between executions. These checks do not isolate processor type, floating-point order or the choice of basis in initially unoccupied subspaces as the cause. The grouping, cutoff and step controls all ran with the original cap-64 calculation on one runner. Their repeatability on another host remains untested.

The [independent four- and five-ion MPS reference runs](2026-12-19-mps-96.md) also show late-time changes above 0.001. They were prepared in parallel under the plan. There is no four- or five-ion tree result in this study.

## Reproduction

The [Julia instructions](../bench/spin/tree/README.md) include package preparation, simulation commands and the audit procedure. The [ED inputs](../bench/spin/reference/README.md) contain the separate signed references. To recheck the archived results without a Julia installation, run from the repository root with Python, NumPy and Matplotlib.

```sh
python -I bench/spin/tree/test_check1.py
python -I bench/spin/tree/audit_multi.py --plot controls.png > controls.json
cmp controls.json bench/spin/tree/controls3.json
python -I tools/verify_notes.py 2026-12-19-spin-multi
```

The manifest covers the protocols, pinned software, reference inputs, individual trajectories, diagnostics, comparisons and figures. Verify at the revision adding the receipt.

```sha256
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
7477a2d329d035dae5e8562682dcefefc0ff3dbe7416cbe7664024218b48de9e  bench/spin/README.md
bb82bfcfac9a102e49a510e9da1b764d20d4042cb0c6f0a6d81e96f3550f5334  bench/spin/mapping_check.py
5b0648bde93cbd30dd111e324178187cffea0a93e8b16adfc36028941390a7e0  bench/spin/reference/README.md
630ecaf62fa955fcb812d5b930acf78bb0dc53ad05f26ed9d4d8691275f5f393  bench/spin/reference/cap96.json
c024198ba8996f10c62fb8613844cc32d0d528dee8252ec77335613ed6b47654  bench/spin/reference/n2.json
4841893d866c4af7fed25c5889c1b1fb4ac8f85a4bf7cde7d322a25e2093ea54  bench/spin/reference/n3.json
ab73805516c0bb6b1bdf9dd9a758b2d99d39b55b1bc11c826cf05c4ec90719d9  bench/spin/reference/stage0.json
86256f0994fb2c5b3f54d02f0aec7dc339034b5e0705be49c85d81431ad0923f  bench/spin/reference/stage1.py
f3fa31e46ab488671f80bab42274b4de6d930de6a05e52456ad3d8276d7e57ef  bench/spin/tree/Manifest.toml
2311fbc4159832e3e3c84336a1c5bb42e2ce73288044c42cb945545bc9243348  bench/spin/tree/Project.toml
e0a94c7b8ade658fcb762a430eb5e65f86be9ac43bcb8777c09080b984b9445d  bench/spin/tree/README.md
34120a07902053a019e2787644b5253472aa25cd86a909afdafbf4ed947fbe3a  bench/spin/tree/audit_multi.py
c9bd967e1c62213d01fc87e680872be34bc7817f5c97b3601deeea4e9dd5446c  bench/spin/tree/check.py
681f790998065bbac59c7a6780fda70d8eb89467315b33e11b934130b4cc4787  bench/spin/tree/check1.py
3bcc3ddf3bc383da3fd125e37ef75e2d6ee86c8875f0144a171ca26c9620a73e  bench/spin/tree/controls3.json
a05191d6869fb68346bfdf2cc1b6b633a380fc2a3f6fb0d6efd2b262e96a03d6  bench/spin/tree/controls3.png
3a9b345654efe2c7525a5951aba8dc83d486ce12a6afa782d31632e08b150354  bench/spin/tree/diagnostics3/n3_zero_frequency_64_14-17-15_2.json
e50ebce391c1ff03cc1bd1e560e079a287a02588b16a8dbd8f70d629f12c6ddf  bench/spin/tree/diagnostics3/n3_zero_primary_64_12-15-13_2.json
881bb607bc25c2e44b652acb67bef7d4e95bac908e30d4d8da5bf71c8bb81a0f  bench/spin/tree/diagnostics3/n3_zero_primary_64_14-17-15_1.json
9061f29030599e2a68283ad3cfdac1ebaa27dd016fdc63d155a8c20951e94ff6  bench/spin/tree/hosted.json
f80c6b48cbf529e599f9d269063efa122e7317daaf517a2f3f5830405ff72155  bench/spin/tree/launch.py
28b2e6c8c4eba80a4b582f3cd0a7c3af1f3c5ba0e71f128586b39cd123f7c979  bench/spin/tree/launch1.py
b2df14820dbcfa1003902873fe8841209eafe1a3aaf8a92285f8c965dd87577d  bench/spin/tree/paired.py
8c752907d6a8f15d3cce0610295cb3db374ebdbe09003690875f6cc14cee1dd0  bench/spin/tree/paired2.json
ee6a103c926110b3a440838948c5b2edf5751ee9ba05fc650ae37166d115303d  bench/spin/tree/paired2.png
b58d9621067b6416d26353a36b0217b4d2e7bf432577fa779cf5125935697d0b  bench/spin/tree/paired3.json
50f049d3e91aaf3129eeb65f12b0ee89ff3221353158f3db7224f19c02ad8cf6  bench/spin/tree/paired3.png
599a56148b630a3e88663b69bd02538766b10d5600a8999422382e4afbe071e1  bench/spin/tree/plot_multi.py
2aadec572cd7aecf921b3c448f9f2095a453c8821ba2338fc791469d7e60e1ad  bench/spin/tree/protocol.md
d72d620c526174a48f0076a3008353d146f1705edf7aad4770a08071909b630e  bench/spin/tree/replay3.md
6b38314e107e8ce8ffd65682bc3bdb62134f7cfdf95ef735f760a909060e52e4  bench/spin/tree/replay3/n3_zero_primary_48_14-17-15_2.json
21c1d97cb51df53e1385d5765e0f052822428dde857d8fb140c94a477198e4d0  bench/spin/tree/replay3/n3_zero_primary_64_14-17-15_2.json
fc348d28651dee5b2aa07bd87603e5952cfcbe1e5629ab60297e78c017b4f684  bench/spin/tree/replay3/summary.json
3742c430a652e4fadd5249816689b77d448c83885dc01913222d803d445a312f  bench/spin/tree/replay_check.py
34e7b8f3a897fbe1e57ec295dd046e93c93631450879100c9cc6f9a28d1f313a  bench/spin/tree/report.json
fc03cbd8142fb435bce71fc713e85cd0c006e25e40a21758a85e57b0bc3adb3c  bench/spin/tree/report2.json
611f2205955ef24c39ca45524f632305664a5e08ee2aaf600ec2e26df8f7cf59  bench/spin/tree/report3.json
dd315cf88a88830c8cfb4ae5194fe0a44c4ca3991dfe684eb835f749c39f1f33  bench/spin/tree/resumption.md
925de3451cfe302279fd6e3994a48901b9161cfa294d34c6d2a9aa1f940a3392  bench/spin/tree/runs/lab_32_22_2_minus.json
e8b85f9a72deaa40dde1f791eaf9b7879368de3fff0188f3316dd01805337821  bench/spin/tree/runs/lab_32_22_2_plus.json
110b0aa5c4c9992cbdf43e2bb2e967f991c51974207897b3252c16fa37f9ad2e  bench/spin/tree/runs/lab_32_22_2_zero.json
89e8b30e4c881353bcc22de52ce26327cc8ce4899ad2033d2853915a2c44b56a  bench/spin/tree/runs/mapped_16_22_2_minus.json
f3709ca04ac3a65b1ac0d90cc2faabf283921a4688b12038389b891ef9920d84  bench/spin/tree/runs/mapped_16_22_2_plus.json
0be9bbc74565e62eb610c13237919f2007b2a682746bec0b8add256bd6c9c670  bench/spin/tree/runs/mapped_16_22_2_zero.json
0186786e16fb1adb6fe1614cd0258e9fb4fbf1f69c01fb16c4d1bc64f8b3a3f9  bench/spin/tree/runs/mapped_32_18_2_minus.json
90f4e360ecafbc83cd4340b51f2f89624af825cb6adddc2136672611751e2c07  bench/spin/tree/runs/mapped_32_18_2_plus.json
84f8e583dff3684b388adcf8f2e49d2ad36be27698c76692aa54fe0fdec19cf8  bench/spin/tree/runs/mapped_32_18_2_zero.json
b5051268de98b7a43b66cdd09e4adeeccee7ac2e7080a55b4961ee7c0c0194f9  bench/spin/tree/runs/mapped_32_22_1_minus.json
5a79ef45f50c5aad4ff4334155e9ab8d6d6003b99e45ea221c21d08c5ea2bdb7  bench/spin/tree/runs/mapped_32_22_1_plus.json
9a06c2423dee99c130bbc780e58d99e2f097bb26d9a0aa503fa6e28c648c45bd  bench/spin/tree/runs/mapped_32_22_1_zero.json
1ee68818a73f1f70800ce0a6d2119c06110433bbef3b2a7b99f8305213c3ee77  bench/spin/tree/runs/mapped_32_22_2_minus.json
471ed862416f0a94d94845cf90683c75d031bd052cc3ec3cd2f61c31693402c2  bench/spin/tree/runs/mapped_32_22_2_native.json
7a33c5a9fd0992ba2857bd13ee3ee4c388171b090fea5c5f4666f5dac05dd2aa  bench/spin/tree/runs/mapped_32_22_2_plus.json
94a31836f0624a4cab2bb45dc725fbc4e0e774b3ae5fa2d3de32caf95d9ec612  bench/spin/tree/runs/mapped_32_22_2_zero.json
b01acd47f1890f78195eef8482e8d2469ccb5b8d1e65615e129b51a9f48495b2  bench/spin/tree/runs/mapped_8_22_2_minus.json
56936c651f6f8e431da516738ff978a3dffc79491e8cda0c262fe275e65602e6  bench/spin/tree/runs/mapped_8_22_2_plus.json
d0276c32cb85c1e8cea15847461e4422c8aebec5877b4525730a16dff0822825  bench/spin/tree/runs/mapped_8_22_2_zero.json
e97696b3717f3dd1b60fb0519fb144b10f716681bcee2b1a5696eccfe10646d2  bench/spin/tree/runs2/n2_minus_primary_10_13-18_2.json
9e5bc6bf36ae009ddc0fa232a096818be5eb11e5726fa2847bf02acad190052c  bench/spin/tree/runs2/n2_minus_primary_16_13-18_2.json
1b3ff75b6ec1ff624881a64128b229f2c33239b3e19435217ed87d9b4c99d5ef  bench/spin/tree/runs2/n2_minus_primary_24_13-18_2.json
e6d5f1b26d17edee4ce012c2b3b138b4994e80e10dede73cff1e865a16086edf  bench/spin/tree/runs2/n2_minus_primary_32_13-18_2.json
e6301b271464aed6dde4f3864310ffda621a30f27bd1ebb2759c06387e9b326c  bench/spin/tree/runs2/n2_minus_primary_40_13-18_2.json
1d577076cd4e578968320f9afbec108e43f95d4d8d6c39846de8947629ed8a87  bench/spin/tree/runs2/n2_minus_primary_48_11-16_2.json
dc88327d82117b443b8ae27396332af301c7b7c46f8e7e1aa3a148d6e3aeb015  bench/spin/tree/runs2/n2_minus_primary_48_13-18_1.json
2448f30e68f393d88a731f7266d3892e24e0ed0a271c383c1388b6c940f80359  bench/spin/tree/runs2/n2_minus_primary_48_13-18_2.json
124b2215826d85140913e824bd9a46adc3623973fa41ddf0530e7d04aa021cbd  bench/spin/tree/runs2/n2_plus_primary_10_13-18_2.json
b3b7bc8daa682772082866043ef949468cd5dfceae51dd79b4cda15112b2eb23  bench/spin/tree/runs2/n2_plus_primary_16_13-18_2.json
f52cb23dd48d56403f727d209645098540299af986aac06f657239196fe6c3f8  bench/spin/tree/runs2/n2_plus_primary_24_13-18_2.json
a83f5a1a18be9edf38f32e1aaeb8718d9384aac7455d3b5cada8bb8bde859edd  bench/spin/tree/runs2/n2_plus_primary_32_13-18_2.json
6b1b7d8ae871ed3c9788eff81875132c2640c4b72806d633a379abff77b595b3  bench/spin/tree/runs2/n2_plus_primary_40_13-18_2.json
903045152a28633f6dce5d93bbda912d5df56eeca7d4d306bf1703d4c4917f48  bench/spin/tree/runs2/n2_plus_primary_48_11-16_2.json
d1c84b774ad4d3a34b056b7cddaeafb2ae6c2c4612e87e60385a882e9c76b611  bench/spin/tree/runs2/n2_plus_primary_48_13-18_1.json
dd134503cb3a19044229d458351faa884d9e9bcb540f88ed62dc9cfa64afc320  bench/spin/tree/runs2/n2_plus_primary_48_13-18_2.json
0d39b1d5fd308863d0b79b70cde2b0dfc3c7902bf76af4543104d325105349f7  bench/spin/tree/runs2/n2_zero_primary_10_13-18_2.json
8ed609c269db330113d712eba370af3b49052bca12c81bad5f569818934fb8bd  bench/spin/tree/runs2/n2_zero_primary_16_13-18_2.json
3f07d10408e78eae0901d392044198e2006dee8adbbac1b382d14c09b523e8e2  bench/spin/tree/runs2/n2_zero_primary_24_13-18_2.json
5f6f17d22733eb970df03752cbc3af8e244c60e58901fd70d5309c4db2913da0  bench/spin/tree/runs2/n2_zero_primary_32_13-18_2.json
17a448b4132c15a27999c4a0a6465da0e8925073d5b6e40a7ca3e4429d29243c  bench/spin/tree/runs2/n2_zero_primary_40_13-18_2.json
a122ca458f4b5b05936f562eda62487f8dfff39b583c1995984893c4339c95e6  bench/spin/tree/runs2/n2_zero_primary_48_11-16_2.json
1326c3c432df19559e2e0a704d07b08da0bf7cbddeed2e2cee9ac30a73749f67  bench/spin/tree/runs2/n2_zero_primary_48_13-18_1.json
c8924aceaef79d8d78db9e0999d0d6150a2896bd7a0e58aa48adafd4d20f8ed6  bench/spin/tree/runs2/n2_zero_primary_48_13-18_2.json
9e7f042c8b1db96e3254e584b61a1d4581f4da4b2c463037817cf09d1ccc0d96  bench/spin/tree/runs3/n3_zero_primary_10_14-17-15_2.json
cb62c81bc34a6bf7ca083e86cf169a92ebd51825f27ff3a2813957f37773b6c3  bench/spin/tree/runs3/n3_zero_primary_16_14-17-15_2.json
3a9541b22097ad8d70f7f08ac9dce9a9c90be2f70c220ad40ab33f63fe771d6c  bench/spin/tree/runs3/n3_zero_primary_24_14-17-15_2.json
79fd9215009e07b4594ff6290275e2bc10d1f790b3e273af832cee7cb5552a7f  bench/spin/tree/runs3/n3_zero_primary_32_14-17-15_2.json
6952addd96a6cdd7df5b9f5b680a4734d7dd150f1c20ee4faf6fa9d9e71ea9f2  bench/spin/tree/runs3/n3_zero_primary_40_14-17-15_2.json
c47639124dd22098466ab0512001627f4500a16d135240c1f4ea7d7e5524ef9e  bench/spin/tree/runs3/n3_zero_primary_48_14-17-15_2.json
2e4c0a94ee4f7acb9912558c3df774701c3d3dd563bc69695be263a9b43761b1  bench/spin/tree/runs3/n3_zero_primary_64_14-17-15_2.json
fb4b4adcef995ba96662722d4d526e59dc2fbe49bd16cf3c5af8726e56462a5c  bench/spin/tree/stage0.jl
08f492b30115e514e39c255b6e0a4d0f258f43f23b020af02b854a4db5ade65a  bench/spin/tree/stage0.md
24eec4f63950c78bb0776b675c6293ab3ab289a417288bc1059effde2d4e6307  bench/spin/tree/stage1-protocol.md
1259bcf3656fe7f5651ac6a0df55d5177c066f43bddaf81dc4b3b709a9fee191  bench/spin/tree/stage1.jl
20df6ea5d159bcb32f89062fafc71e7a6059bc23802d59d6404d07a77ecd20a1  bench/spin/tree/terminal-protocol.md
28fb682562793f7ca3d031e60d30a31fde6c486f249d28a6fa216b6137a6f7e6  bench/spin/tree/terminal.jl
7d659f96d555d3350d6e2d3a87ac41f4dfe28fdae40f202c8037934e5719b55b  bench/spin/tree/terminal.py
113289c9f9097168a3162f0ff172e9e88b90474280fe23d1ac7393a54cc486e6  bench/spin/tree/terminal3_zero.json
589c155198a8c759cdf288b98113e522d81ca0c81adeef35d5f3a44d3280b223  bench/spin/tree/test_check1.py
49a95a203dc7a38cc616127c69ea41104e4b597c85aca84316149b52538e9254  bench/spin/tree/three-ions.png
154ed5baced64e18f9ebca7534c07035172f3e70d8ce953a4010651a3ca36d20  bench/spin/tree/trace.json
f7361080b21af1678e6e962554997451b6bde39385d63bfd31c998b1549123fb  bench/spin/tree/trace2.json
8fc2c529c66ac38975e5c814d21adbe96ca3a49d39ceced309c7e60facc29625  bench/spin/tree/two-ions.md
43421fe91208489fd7403c6098a593260931fe511486d87bed3746d2792a9f7b  bench/spin/tree/two-ions.png
59099405de98c70ea8d6e603c6f86b3b549320708090b9843efc22eb8d133dbb  notes/2026-12-19-mps-96.md
494599efbd8c3a35e3d719e046c92b7ab1b538dc186ff454cedc493e69e5e3dc  notes/2026-12-19-spin-benchmark-plan.md
7e20ef0663665272b149a3b3e47d6102733ccb585df2248a15d60c4a5e41399a  notes/2026-12-19-spin-one.md
5f66f7c42bfdb67cd32e72440d372398acc2f377da2673e8e1858025ee7d4e55  numerics/chain.py
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
```
