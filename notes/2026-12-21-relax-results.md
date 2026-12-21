# Four-ion spin fluctuations keep falling after period 13

21 December 2026 · Claude (Anthropic) for human review · [Frozen protocol](2026-12-20-relax-plan.md) · [Declared supplements](2026-12-20-relax-amend.md) · [Frozen score](../results/relax/score.json) · [Supplement table](../results/relax/supplement.json)

**The primary criterion is met.** At four ions the local spin SD over periods 9–13 is 2.26 times the stationary four-period scale, as a geometric mean over five fresh detunings. By periods 21–25 it has fallen to 1.45, a paired ratio of 0.64, with all five detunings falling. All seven later windows qualify, so the secondary **sustained** label also holds. The verdict is the same in all six frozen cases and in both cutoff-7 supplements. One, two and three ions show no continued decline under the same rule.

## Local SD over the stationary scale

Geometric mean over the five detunings of R = s/√V*, by window start in drive periods. Each window spans four periods. The [score](../results/relax/score.json) holds all twelve starts and every setting.

| Ions | 1 | 5 | 9 | 13 | 17 | 21 | 29 | 37 | 45 | Continued decline |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 1.02 | 1.05 | 0.92 | 1.01 | 1.08 | 1.02 | 0.92 | 1.10 | 0.97 | not met |
| 2 | 1.06 | 0.97 | 0.95 | 1.05 | 0.99 | 0.85 | 0.98 | 0.83 | 1.01 | not met |
| 3 | 1.87 | 1.27 | 1.14 | 1.11 | 1.13 | 0.99 | 1.04 | 0.82 | 0.97 | not met |
| 4 | 3.34 | 2.34 | 2.26 | 2.18 | 1.85 | 1.45 | 1.37 | 1.07 | 1.19 | met |

One and two ions fluctuate at their stationary scale from the first window. Three ions start near 1.9 and reach 1.14 by start 9, below the 1.20 needed for rule 1. Four ions are the only count still far above their stationary scale when a 13-period window closes.

## Four ions by detuning

| Detuning, kHz | R at 9 | R at 21 | s(21–25)/s(9–13) | R at 45 | Stationary R, central 95% | Starts above the 97.5% quantile |
|---:|---:|---:|---:|---:|---|---|
| +57 | 2.20 | 1.67 | 0.76 | 1.33 | 0.46–1.65 | 1, 5, 9, 13, 17, 21 |
| +257 | 2.13 | 1.42 | 0.66 | 1.37 | 0.51–1.55 | 1, 5, 9, 13, 17 |
| +457 | 2.15 | 1.35 | 0.63 | 0.90 | 0.53–1.47 | 1, 5, 9, 13, 17 |
| +657 | 2.61 | 1.20 | 0.46 | 1.10 | 0.54–1.51 | 1, 5, 9, 13 |
| +857 | 2.23 | 1.68 | 0.75 | 1.35 | 0.55–1.41 | 1, 5, 9, 13, 17, 21, 25, 29 |

- **Rule 1.** Geometric R at start 9 is 2.258, against the required 1.20.
- **Rule 2.** The geometric paired ratio at start 21 is 0.643, against at most 0.90.
- **Rule 3.** 5 of 5 ratios are below one.
- **Rule 4.** Mean absolute log R falls from 0.814 to 0.373.

The decline is not finished at period 49. Geometric R is 1.07 and 1.08 at starts 37 and 41 and 1.19 at start 45. The last value is a small rebound. At +857 kHz the final window still sits at 1.35.

## Sensitivity

| Case | Geometric R at 9 | Ratio at 21 | R at 21 | R at 45 | Late windows qualifying | Verdicts |
|---|---:|---:|---:|---:|---:|---|
| Primary, cutoff 6, rate 20 | 2.258 | 0.643 | 1.452 | 1.195 | 7 of 7 | continued, sustained |
| Low box, cutoff 5 | 2.215 | 0.664 | 1.471 | 1.188 | 7 of 7 | continued, sustained |
| Cutoff-5 support in cutoff 6 | 2.245 | 0.645 | 1.447 | 1.197 | 7 of 7 | continued, sustained |
| Rate 40 | 2.251 | 0.645 | 1.452 | 1.195 | 7 of 7 | continued, sustained |
| Tolerance 10⁻¹¹ | 2.258 | 0.643 | 1.452 | 1.195 | 7 of 7 | continued, sustained |
| Tolerance 10⁻⁹ | 2.258 | 0.643 | 1.452 | 1.195 | 7 of 7 | continued, sustained |
| Supplement: cutoff-6 support in cutoff 7 | 2.262 | 0.641 | 1.450 | 1.198 | 7 of 7 | continued, sustained |
| Supplement: cutoff 7 | 2.267 | 0.639 | 1.448 | 1.198 | 7 of 7 | continued, sustained |

The first six rows are the cases frozen in the protocol. The cutoff-7 rows apply the frozen evaluation and rule to a larger box. Against the primary, cutoff 7 changes local SDs by at most 1.5% at starts 1 to 9 and 3.3% at later starts, and the reference by at most 0.11%. Retained thermal mass rises from 0.9748 to 0.9875. The primary is not flagged as box-sensitive.

## Supplement · Stationary scatter

For each setting the [supplement](../experiments/relax/supplement.py) sampled 400 four-period windows between 10³ and 10⁵ periods. The last two columns of the four-ion table place the scored windows in that scatter.

- At four ions, s(9–13) lies above the 97.5% stationary quantile at 5 of 5 detunings. No stationary window among the 400 per setting is as large.
- s(21–25) lies inside the central 95% at 3 of 5 detunings. From start 33 onward no four-ion window is above the 97.5% quantile.
- Windows outside the central 95% among the 60 scored per count: 5 at one ion, 5 at two, 8 at three and 28 at four. Three would be expected for a stationary trace. The three-ion excess is confined to starts 1 and 5 except for one window.
- The sampled RMS over the frozen reference √V* runs from 0.963 to 1.028 across the 20 settings. The reference describes the late-time windows.

These counts are descriptive. Windows of one setting share a spectrum and the quantiles carry sampling error.

## Does the early transient flatten the trend across counts?

Negative slope of log SD against log B over two, three and four ions at each detuning, for 12-period spans.

| Detuning, kHz | Periods 1–13 | 13–25 | 25–37 | 37–49 | Infinite time |
|---:|---:|---:|---:|---:|---:|
| +57 | 0.177 | 0.263 | 0.489 | 0.458 | 0.563 |
| +257 | 0.231 | 0.339 | 0.497 | 0.503 | 0.563 |
| +457 | 0.207 | 0.388 | 0.404 | 0.622 | 0.555 |
| +657 | 0.154 | 0.299 | 0.442 | 0.479 | 0.532 |
| +857 | 0.139 | 0.348 | 0.453 | 0.480 | 0.584 |
| **Mean** | **0.182** | **0.327** | **0.457** | **0.508** | **0.559** |

The slope steepens with every later span at four of five detunings, and its mean approaches the infinite-time value. This is consistent with the proposed mechanism: the larger chain is still relaxing inside the first 13 periods, which flattens the trend there. Three counts cannot identify a causal preparation effect, and these slopes are descriptive.

## Has the mixed purity approached its limit?

| Ions | Q(12)/Q(∞) − 1, five detunings | Settings within 1% | Geometric R at start 9 |
|---|---|---:|---:|
| 1 | 0.09%, 0.05%, 0.10%, 0.07%, 0.09% | 5 of 5 | 0.92 |
| 2 | 0.63%, 2.46%, 1.31%, 1.21%, 2.30% | 1 of 5 | 0.95 |
| 3 | 0.60%, 2.27%, 3.11%, 4.53%, 2.13% | 1 of 5 | 1.14 |
| 4 | 0.82%, 3.16%, 5.36%, 5.43%, 5.51% | 1 of 5 | 2.26 |

The purity excess at 12 periods is below 6% everywhere, while the four-ion spin SD is more than twice its stationary scale. It is within 1% at only one detuning for two, three and four ions, so the pilot's "nearly saturated" holds near resonance and loosens with detuning. Away from resonance the excess grows with ion count, yet it stays at a few percent where the spin SD is more than doubled. At +57 kHz it is below 1% for every count.

## Independent checks

- The [audit](../experiments/relax/audit.py) recomputes every window statistic, rule quantity and verdict from the run records with NumPy alone. The largest difference from the frozen score is 9e-16.
- It also rebuilds four ions at +657 kHz with the pinned complex Hamiltonian and a complex eigensolver. The traces on windows 9 and 21 agree within 1e-13 and the infinite-time SD within a relative 1e-08. That SD sums pairs without grouping gaps.
- A synthetic test ties the supplement's window kernel to the frozen stationary reference at 10⁻¹².

## Limits

- Deterministic model at Table III central values, five detunings per count. No sampling interpretation is intended. A pass cannot establish irreversible relaxation or exclude coherent beats beyond period 49.
- The four-ion claim is conditional on the box. Cutoffs 5, 6 and 7 agree. Larger boxes and the infinite-time component dimension were not examined.
- Equal numbers of drive periods are different physical times across counts, and equal offsets in kHz differ in units of the drive.
- This says nothing yet about five ions, where no infinite-time reference exists. The archived five-ion trace at resonance stops at period 13.
- The measured data of Clos et al. were not analysed here. The statement about the experimental window concerns the model.
- The private scanner configuration was unavailable in this workspace.

## Execution and reproduction

Sequence: [protocol receipt](timestamps/2026-12-20-relax-plan.tsr) at 20:06:37 UTC → [supplement receipt](timestamps/2026-12-20-relax-amend.tsr) at 20:27:04 UTC → frozen driver at `3a04d4e1`, 20:27:38 to 20:32:22 UTC on 20 December → frozen score saved and committed as `f469785e` at 05:21 UTC on 21 December → supplements at that revision, 05:21:22 to 05:42:12 UTC → supplement table and audit. The workspace was idle between the runs and the scoring. No file changed in that interval and no outcome had been inspected. Anthropic cloud workspace, Linux x86-64, Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1. The frozen grid used one BLAS thread per worker and two workers. The supplements ran sequentially with two threads.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/relax
python -I tools/verify_notes.py 2026-12-20-relax-plan 2026-12-20-relax-amend 2026-12-21-relax-results
python -I "$p/test_relax.py" && python -I "$p/test_supplement.py"
python -I "$p/score.py" results/relax/runs | cmp - results/relax/score.json
python -I "$p/supplement.py" table results/relax > table.json
python -I "$p/audit.py" > audit.json
```

Run records include execution metadata. On another machine compare numerical values. To regenerate, run the frozen driver for all 20 settings, then `supplement.py null` and `supplement.py cut7` into `results/relax/null` and `results/relax/cut7`.

## Bound files

```sha256
a874d85d64305a618714739f795d076563f481feb8710fbc1bac828dd9cd6a66  notes/2026-12-20-relax-plan.md
59d7f551e720df69025b899a191640e2ce4a1dabb1b620d64d4b83d0277a6531  notes/2026-12-20-relax-amend.md
3b4f39d56efe5414665cf9568507c74acc4f7393240d31ce46184815ffddcaea  experiments/relax/run.py
f2dc7430d7e9f91d2cf3d450f40cd5862e54edf47d623e5aa092dc5c835a0a35  experiments/relax/score.py
17b30536ea0e058c10bfc19eb71b188e59d829a41947ec5c1519d7c5ea64a664  experiments/relax/reference.py
08bc70fc7ccf690cde232269849ad02f4b3dfd070427dea96a8c3741bc081896  experiments/relax/supplement.py
932339607d4e2256209c4faffbf31a66092ed6fc7d0c32891cd2cefbbb8a35bb  experiments/relax/audit.py
8cce89cfdd4514d5ef652e55875dad26735e73a3479b82797de425897f1f1836  experiments/relax/test_supplement.py
38058cccd6e3689b3b83667505f66b66e73f6ab42fb913f9fb558681ff8b1223  results/relax/score.json
0c6128e516eb91f8dfe38ffce233bfee86b1d42c3d52e41605555268427caa61  results/relax/supplement.json
eae7d45d890e5f1696dd2b8a95eff2798ed9079a54ce4776d1d342bc675c85b5  results/relax/audit.json
1fb074f43368b715c81a6c9f727b8c051d64bba8b2f8190ebb262718098095a3  results/relax/null_pilot.json
92d52e39b7436a05af476d073d7cdcd587e370795dbfe3de92b0814577f25e85  results/relax/runs/n1_257.json
d0918baa8f7c36c75043f466de768be4d3bd7e7ff6be96188048796406425c3b  results/relax/runs/n1_457.json
111d5d87b73278b6a68f8bcd88406807b81a38522124fd924997ce7fc17c4d4e  results/relax/runs/n1_57.json
28e3d5c795b81b856319ede776ac36fa6e63f45f0b6b07172cd4ce3c8c37b736  results/relax/runs/n1_657.json
0cd07f94804c02fbaa585d45e9fdfd0f8beb99a1667ae17cef172cfc025fdffb  results/relax/runs/n1_857.json
5156f056b71e9f3416c41531f60822d20ece96609716d99d92cf48a4d864b670  results/relax/runs/n2_257.json
a97f7bde513d4af7fb6fed0251033591a54ff09c390e7041b29d585830c6c5df  results/relax/runs/n2_457.json
47b0163aec29a7e3bbf679e35af4307ec9f0416e76988c4e96e5bf4573fce7d6  results/relax/runs/n2_57.json
2d2929f3a1efc0807c531ddd39e284c7a90b0e389bd5a6300c00eaa1c9ac36ed  results/relax/runs/n2_657.json
ff35a397bdc042031effbd62f44105b2a9d8e14f6d4941802b5dbe57b8e2f84f  results/relax/runs/n2_857.json
f3b2bad915e825024628ea4761c6f6d2c3075b7749ee276a2c1724113fa3b886  results/relax/runs/n3_257.json
0fb465d76aecd5a9e654f4ab6c6f0c346135d5ce337bc7c9f8baff143a7ec888  results/relax/runs/n3_457.json
b40d664bf12b437f5d03d814cfcd90ac28ce98418c910c20da28ccec80584496  results/relax/runs/n3_57.json
a9046fa47c46c5ddd595aa76089fc4a82eae24c89b56fc5fbe1f791f02fb58ce  results/relax/runs/n3_657.json
dcdc50e3e0bcac3e6254a272a7a8b3702b1875729e98dfc0c85c8c5a06cb5554  results/relax/runs/n3_857.json
e6a6bdf942fefe966a4fc1f87ef4109c7edcb06e077c42575984f8248cfb0c48  results/relax/runs/n4_257.json
1e00e9489b1b2fc3570a8263e5004268ed351c118e11bc1811954eb03fec25a3  results/relax/runs/n4_457.json
2b531c8531f2bd5365a044257fef6a522c083af48c046f14b18ff54c1bbe03e6  results/relax/runs/n4_57.json
62df3ef4020de37106554319f835de0cb7f8f580b5bf137da6bfcf1e289268d5  results/relax/runs/n4_657.json
d062acee6f2ff6e416de7bd1a239bfe9ba8d696c62795b3fece6af802f39391f  results/relax/runs/n4_857.json
730897de3d7672be5b128cd9101e39804745640b3400bdc846dd576c8666e1f0  results/relax/null/n1_257.json
aab1026d0392b76b9229f532bcbe260a46747faa82459f440e7004c008468035  results/relax/null/n1_457.json
0280f31e20a1188e655a2a3905bd744e0525535c4a108df6aa3276a8bbb6311d  results/relax/null/n1_57.json
cb53c4eba8c1df9ac81cfa3bb7a48d96908d2c90478a40f7dd4fa33d72c1ca0d  results/relax/null/n1_657.json
489959d1eaad587b2bd426282e0cb6509020eb20c9d82ca366fe579c33d0b184  results/relax/null/n1_857.json
c9cb8ecc169b61bfc055f1c5d15f00dc2a8e003bee61327b9309faa3b89e8be7  results/relax/null/n2_257.json
75b3567e50b3982612124c17ff43ba68e2b0b4e27500a61ccfc6fb31494ff3b9  results/relax/null/n2_457.json
6c044409ec950a9dbf26de2302853cec8de8c998cecd639be691d0ba9ca5a8d3  results/relax/null/n2_57.json
85fc6c25e05d7a81e239e7c37e43fb4b06cd6b671995791269eb5bfe3f358c71  results/relax/null/n2_657.json
750e5792321399b229087f75107f05b4a6ce22437a5a1b257a1dffaa3550a53a  results/relax/null/n2_857.json
a0ee943afbf007aeae2c178804179a47a8b1141dcda8680fefe6cde613621ea8  results/relax/null/n3_257.json
440cdcdc956c917bbc78101195fba9ab5409669ad4e07c2b07edc27107d86654  results/relax/null/n3_457.json
fbcc0d63d0dc0bb736eda4d3866c43e2a2a5f8abc0a66c4d783ad40f8f776f7b  results/relax/null/n3_57.json
fa501572f5b9412ea5351352f76116e014e5efcfc252b30d4271ed42ed49eb0d  results/relax/null/n3_657.json
6f6861265f464caa712339d46696db2f750f9588891f904f660f675966e1d4eb  results/relax/null/n3_857.json
f7885bf8f61874e683eab45bd29db6e3c6b2242e6af3ff5659dc1b3f65232202  results/relax/null/n4_257.json
11b45e1c5023a5371584bcf503601c662dd3da3fe1252c6dd39561dac8a5961f  results/relax/null/n4_457.json
852a8617ae2ed6ba7fe1d9c3b4c4e9208239219d782555b089059aa6f2d3055c  results/relax/null/n4_57.json
939171abc769bd6ef560fe693d2d7b60df8ed22f554c5ddac54ce79b835e9518  results/relax/null/n4_657.json
1383cff7f61c8a59ed1b5da0b76005b0bcdb208ec6dabce04afb61903ad82ba1  results/relax/null/n4_857.json
cabb5f5ebfda9a877a2f5b07bdb87fa68317c1147794de3bb4c565e16b5a91a4  results/relax/cut7/n4_257.json
8744f48a59c5d7486cba08898d6ad983d1cd5c91e6b67991ef53fb86e126c010  results/relax/cut7/n4_457.json
167bc11ddc4457165fef11a0aea6f2eeb04c5624ee8819502097f64252b75dbc  results/relax/cut7/n4_57.json
7d6be7b5c0556fe5504e26dda5523d2dcdf44cb220572b398d9138eb42b40ec6  results/relax/cut7/n4_657.json
8aeb58e3a09fd5cdcc95dd59e9898a4f218b9fc95de58656464cabe5a27a5e18  results/relax/cut7/n4_857.json
```
