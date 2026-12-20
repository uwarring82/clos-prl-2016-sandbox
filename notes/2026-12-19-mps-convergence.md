# Thermal MPS convergence at bond caps 48 and 64

19 December 2026 · Claude (Anthropic) · Follow-up to the [purified-MPS note](2026-12-19-mps.md) for human review

**Raising the bond cap to 64 meets the 0.003 criterion in the small boxes against dense ED, and up to 6.5 periods in the large boxes; after 9 periods the large boxes still change by 0.002–0.003.** At cap 64 halving the step changes the thermal spin trace by at most 0.0010. Between caps 48 and 64 it changes by at most 0.0022 (four ions) and 0.0021 (five ions) at 0.05 periods per step, and by 0.0033 and 0.0029 at 0.1 periods. Below 6.5 periods every such change stays under 5×10⁻⁴.

![Absolute changes of the thermal spin trace between runs. Up to 6.5 periods they stay below 5×10⁻⁴; after 9 periods the cap increment from 48 to 64 still moves the trace by up to 3.3×10⁻³.](../bench/methods/results/mps/convergence.png)

## What was run

The solver, inputs and boxes are those of the purified-MPS note at `e40ae08`, unchanged: `bench/methods/run_mps.py` with tolerance 10⁻¹², the large boxes (9, 11, 11, 11) and (5, 11, 12, 9, 21), the small boxes 6 and 4 per mode, 131 samples over 13 bare periods. New runs, each with one BLAS thread:

- large boxes: caps 48 and 64 at one and two substeps (0.1 and 0.05 bare periods), and cap 40 at two substeps;
- small boxes: cap 48 at two substeps and cap 64 at one, against the saved dense ED.

All runs read `bench/methods/results/n4.json` and `n5.json` with the SHA-256 recorded in the earlier MPS runs. [`mps_convergence.py`](../bench/methods/mps_convergence.py) computes every number below from the saved records into [`convergence.json`](../bench/methods/results/mps/convergence.json).

## Results

Each entry is the largest absolute change of ⟨σz⟩ over the 131 samples, with the largest change up to 6.5 periods in brackets.

| Comparison (cap / substeps) | Four ions | Five ions |
|---|---:|---:|
| 40/1 against 48/1 | 0.0030 (0.0004) | 0.0042 (0.0007) |
| 48/1 against 64/1 | 0.0033 (0.0005) | 0.0029 (0.0003) |
| 40/2 against 48/2 | 0.0019 (0.0005) | 0.0056 (0.0007) |
| 48/2 against 64/2 | 0.0022 (0.0005) | 0.0021 (0.0003) |
| 48/1 against 48/2 | 0.0018 (0.0002) | 0.0014 (0.0003) |
| 64/1 against 64/2 | 0.0009 (0.0001) | 0.0010 (0.0001) |

| Small box against dense ED | Four ions, RMS / max | Five ions, RMS / max |
|---|---:|---:|
| cap 32, one substep (earlier) | 0.0017 / 0.0044 | 0.0021 / 0.0082 |
| cap 48, one substep (earlier) | 0.0009 / 0.0044 | 0.0005 / 0.0017 |
| cap 48, two substeps | 0.0008 / 0.0035 | 0.0007 / 0.0030 |
| cap 64, one substep | 0.0003 / 0.0017 | 0.0002 / 0.0008 |

- **The step is not the limiting error at cap 64.** Halving it changes the trace by at most 0.0010.
- **At a fixed cap a smaller step can be worse.** In the small five-ion box, cap 48 moves from 0.0017 to 0.0030 against dense ED when the step halves, because twice as many compressions truncate. Step and cap have to rise together.
- **Cap convergence is not monotone for four ions at one substep.** The increment from 48 to 64 changes the trace slightly more than that from 40 to 48 (0.0033 against 0.0030), with the largest changes at 12–13 periods. At two substeps the corresponding values are 0.0022 and 0.0019.
- **The norm drift falls with cap and step.** At 64/2 it is 5.9×10⁻⁵ (four ions) and 6.9×10⁻⁵ (five ions), against 3.9×10⁻⁴ and 4.4×10⁻⁴ at 64/1.

## Against the typicality references

At 64/2 the MPS trace differs from the PR #20 typicality reference by RMS 0.0064 and at most 0.0157 for four ions (R = 64, RMS standard error 0.0090), and by RMS 0.0128 and at most 0.0383 at 6.7 periods for five ions (R = 16, RMS standard error 0.0110). The mean squared ratio of difference to pointwise standard error over the 130 positive times is 0.67 and 1.46. Neighbouring samples are correlated, so these ratios are not a goodness-of-fit test. The five-ion difference is several times larger than any MPS cap or step change above (0.038 against at most 0.0056), so it is dominated by the typicality reference or by a systematic difference between the two estimators. Trajectory-level standard errors or a larger R would decide which.

## Decision

The MPS meets the 0.003 criterion against exact dense references (small boxes, cap 64) and, in the large boxes, up to 6.5 periods. It does not yet demonstrate it after 9 periods: the last cap increment still moves the trace by 0.002–0.003. The next steps are a cap of 96 at two substeps (about 1.5 h per run on one core, by the χ³ scaling of the timings below), a truncation by discarded weight instead of a hard cap to separate the two effects, and trajectory-level errors for the five-ion typicality reference.

## Timing and limits

| Run (cap / substeps) | Four ions (s) | Five ions (s) |
|---|---:|---:|
| 48/1 | 405 | 459 |
| 40/2 | 708 | 800 |
| 64/1 | 814 | 944 |
| 48/2 | 830 | 939 |
| 64/2 | 1,562 | 1,901 |

Two processes ran at a time on a two-core cloud host; for about 11 minutes the four small-box runs overlapped with the queue, which inflates the 40/2 times. Times are illustrative. Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1. All statements concern the same equal-mass, end-spin, zero-detuning model at the Table III central values, and cap changes do not bound the error against an infinite bond dimension. The run order is in [`convergence_log.txt`](../bench/methods/results/mps/convergence_log.txt).

## Reproduce

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p replay
for n in 4 5
do
    for run in "48 1" "64 1" "40 2" "48 2" "64 2"
    do
        set -- $run
        python -I bench/methods/run_mps.py "$n" "$1" "$2" > "replay/n${n}_$1_$2.json"
    done
    python -I bench/methods/run_mps.py "$n" 48 2 --small > "replay/n${n}_48_2_small.json"
    python -I bench/methods/run_mps.py "$n" 64 1 --small > "replay/n${n}_64_1_small.json"
done
python -I bench/methods/mps_convergence.py replay/convergence.json replay/convergence.png
```

`mps_convergence.py` reads the archived records in `bench/methods/results/mps/`; to compare a replay, copy its files there in a scratch checkout.

The SHA-256 manifest below covers the solver, the new and earlier records this note uses, the analysis script and its outputs, and the archived [independent review files](../review/2026-12-19-independent/README.md). No DFN timestamp has been requested for this note.

```sha256
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
c68ab0a5711325c006071dae1c7fef7853f3f1860e541fe0d31d1e6eb011288c  bench/methods/propagators.py
1f2bb3d9f3238d13f438117194c46b0d852f0194d0c399d31dea9426a317d2f6  bench/methods/mps.py
0a421161a04da686e33f7b70edbb76f4cd251679501efeb49db1a18040a3ac40  bench/methods/run_mps.py
df96c93823aa23444a8707dc27e44e74c49e5a18c3dc80c9edc70ae2b1619625  bench/methods/mps_convergence.py
3d877597ebad606678b648ae7f7005638e9dd9793c1e1bed3e84160edbc76083  bench/methods/results/n4.json
11e3c7c609d475019aa3f3e26702fddb9416a644311232a89810d1cf401daf88  bench/methods/results/n5.json
34501ee0310c21a57161905dab5739dc6767562e91fcff7a16c47fc53ca3beb9  bench/methods/results/mps/n4_16_1.json
440e3abce82b8a7257b7b9788dfece5ec64f8d6b5345aec5f75cb948ee4fa284  bench/methods/results/mps/n4_24_1.json
0d3efbc1f6e9d1a17b49eaabbb89d952630470affc35c0d65693d27ee3d00fde  bench/methods/results/mps/n4_24_2.json
3bf01044278a6e90d8ddc93ca15957772f07421cad9437ebd498f537c26049a4  bench/methods/results/mps/n4_32_1.json
cc919614dab3693da7608e5797753c96372e1fcfdaa6409ff38f2d532fceb03b  bench/methods/results/mps/n4_32_1_small.json
1ac4b01cb928b13224f32e9c592fef17217d29adb860b90db1bcb89703db51ca  bench/methods/results/mps/n4_40_1.json
211694fe5aa7259fda41a9be478805c67d8cf66e1118375a4d2a3e1ad0d3f6da  bench/methods/results/mps/n4_40_2.json
06adcfd8b484f2a001600e62d4c01fc24c4926c396ae7bcf065ec9d7d5b6ba38  bench/methods/results/mps/n4_48_1.json
01df8a5d575ab11dd8067871b46174c88f28120df3c14f9c9d5a7f0d5c7e2c24  bench/methods/results/mps/n4_48_1_small.json
bfa5f3ef211e5a14e7f436f970b8933fc9bf00d7275278a76dcf21a91a6b6bfe  bench/methods/results/mps/n4_48_2.json
57983e75a16bcca2abe9b1394adae94b829feb37a06ee8203e5b7fcdad2e6cce  bench/methods/results/mps/n4_48_2_small.json
bb94dfbda12893f428ded2bd9a0f1e4eb09c914ced6d43547c651bff32546d86  bench/methods/results/mps/n4_64_1.json
85aabe802a10fd7c36b3a06090996142f6d48f7048f7e57ac3cad3c042226516  bench/methods/results/mps/n4_64_1_small.json
49dc5a049f5a83ee8c4df215ac4ea407201ef9553f3557c974885465692ce002  bench/methods/results/mps/n4_64_2.json
29dd3096527441967993feef42e797d22b2f56ab33674137db009338d05e2c25  bench/methods/results/mps/n5_16_1.json
4ac5d86e9028893feaa6fa92486bad738ec7577b1faf622334b7c2b92d3ea701  bench/methods/results/mps/n5_24_1.json
28c8b4a15cfad5b632fc236e5e52bc5373f86be4130d69941a918ac3e1dea087  bench/methods/results/mps/n5_24_2.json
cddcd31b71e07e148dba2b61baedfcbff1d538d9f7b799219717f4b96d7985cf  bench/methods/results/mps/n5_32_1.json
7512a0e0a541fb1fceef2b47d97ab37381163d05d1f5a64e472f076a5465a816  bench/methods/results/mps/n5_32_1_small.json
b5f9e92c80cbc2483398beebafb63c72fb8087aa2a5aeb000a9ef5bfa8c4ed66  bench/methods/results/mps/n5_40_1.json
0bce8bfa5bf32886fe89e1503df7b76402ff6a7ed6a12fd4c94877b616812582  bench/methods/results/mps/n5_40_2.json
0e6a9fc6bf25fc66df97ef03d37a737b7318b5e82ce5e4d8efad178137c73370  bench/methods/results/mps/n5_48_1.json
5565fbf2773f8792c6c4748b7b5800e060df6ab993a1039fe31a6e3bbe7abeee  bench/methods/results/mps/n5_48_1_small.json
02895c234a105eff44caddb693eb8172e1e24df3634a2f6fdf3bdffecb88886a  bench/methods/results/mps/n5_48_2.json
bc64e88a53984ec96e4c3e01dc59c2a34efd060b6d1dd00011febd096779017a  bench/methods/results/mps/n5_48_2_small.json
24cd31703e933e1473f6b1bca9c86024bf20fb2cc0e45e2874056e4f0b97d4cf  bench/methods/results/mps/n5_64_1.json
942d0a4b3911a0a5ffadd43bb6096c3a1f9ed244bd92cf5af6afe1280c0b16d0  bench/methods/results/mps/n5_64_1_small.json
e9017687d5b630ee6754617935a522b1b4850b3212525732a8f4afab40ab901c  bench/methods/results/mps/n5_64_2.json
490decbe5f3959e9e07a71fd9cab172b0cece5a5434507568d90fda1b40f9f8b  bench/methods/results/mps/convergence.json
e2564049ade7ccb82e48c1b55fe55395e6a08d2501fcdd4be3695aff3cf34a60  bench/methods/results/mps/convergence.png
55d8fd4c0adf475c35c41462b661e6c185aed6f925a92dac64f98bd59519612a  bench/methods/results/mps/convergence_log.txt
dd96183d0e13088dd65ced96b6d9caec68d1c3ec1b6f7bbd1574063017e78571  review/2026-12-19-independent/README.md
c5ebd236980cfe85d4b8de4b8877b7b8f3e784a2082c52512db1c333c4b259aa  review/2026-12-19-independent/conv23.py
6137ac2dfeab1c825fe3a3f0796c7b196ffbe0aa555076c65fc87eeac3251b59  review/2026-12-19-independent/deff_scan.json
fe5786c01381b6e03eceee1f243afd84b4e1f5d529ba9d63d7c8c4e55c276e04  review/2026-12-19-independent/deff_scan.py
e0599bccdab9087b438a1b826f45cde5ed8113c03c1147d21b1d365a70812846  review/2026-12-19-independent/ef_check.py
6e922f2c14da0c7b71c0993ebfad75c18b61dbe9726d23909804a9952f795299  review/2026-12-19-independent/fitN1.py
693c6f8025d335ea524a66e9d583a8cc8289f486df7bd3ced28439125313e548  review/2026-12-19-independent/fitN1b.py
9d1d46226c5b1febfadd490b9c3f00274f3c8b5345883caca7f213ca4cbc1add  review/2026-12-19-independent/fitN2.npy
a55908722d7d624e784382543fa22878f164c9bad4938d12ca168a7050d5fb41  review/2026-12-19-independent/fitN2.py
33cf160ada0c19282cbbf7cecf4a0c0b9cc58bbf82bb205b4dfacfa34def0636  review/2026-12-19-independent/frame.json
ef55e14e8874021a6687355a017101ff6580834519ab76ef00e246e29fbc263e  review/2026-12-19-independent/frame.py
d812203a827ece1978f35a81b411ec84dbfa8d00db00ee24f6d765b96c230f44  review/2026-12-19-independent/indep.py
c4b7a12aa8dd1eb88a8ea1dd6481df4d7c576bbaebc263adf45950faf5595412  review/2026-12-19-independent/mc_obs2.npy
81e7c2780fb5cf4b8c9d485d2dd250c64481bc6475467ed18c220adb7b9eec3f  review/2026-12-19-independent/obs1.json
2ca0f83783ffd5d932b052187b6f39c4859cef020871264ca904801632b69b82  review/2026-12-19-independent/obs12.py
4a7363cd1dbc013f8022687c9f1b31a9f9b54190daca998487aaca1498d327ac  review/2026-12-19-independent/obs2.json
6e2cec4a513b23734f048b05d4593ae093d666ce2757ef77f19cdb46f632a243  review/2026-12-19-independent/obs2.py
53f7961e5fca6d6c1e1c064704c45b503d795579e1f8562d14de7ba75c6484f7  review/2026-12-19-independent/obs3.png
9dcac37f325390ee16965c972320487cf5bf8878a77c15c2823e4c1ae588fd62  review/2026-12-19-independent/obs3.py
b185eec7e17f776d6c12457c8353be8e78d1a8eac4a11173b4075058e015d380  review/2026-12-19-independent/obs3_10_11_12_13_14.json
ca8cfc75e7f411807b6dc58865ca8955d50b11a6d899ca63249b62e03c672250  review/2026-12-19-independent/obs3_6_8.json
d1d520004695e5a7512a6a0008174da3d226a6280acc51a543765adb041abe82  review/2026-12-19-independent/obs3_hi.log
1d81b20b9fdc73a5b505bb48957d1446eeb0a8d0949309f55d70d41344f959a6  review/2026-12-19-independent/p4test.json
8a31fe175671ab76421134de5be8ec4e45de78d5b412a1bde7269b8b715b9f88  review/2026-12-19-independent/p4test.py
cb77c47ed0b5cac4fa159739653c0e3719ad375c2da04050d8ed254856e6c591  review/2026-12-19-independent/review.md
29a80b42a0d79c069f42c42ea455eaacd5e3f0f635fa6c77fd2d76bdb5a7fdd3  review/2026-12-19-independent/t1.py
1fb3b19284cf7b02331ee5fc40623921a1d1b4bd13bdfea6fa16dea129c3668e  review/2026-12-19-independent/trace_N2_branch.npy
355b2ca9375bba9371f96cdae81a0da3d87df4d33b0db002597c4a666993e1f3  review/2026-12-19-independent/trace_N2_com.npy
9f03366f5d8ed0dbb0746d0842a8186376e444452e4e31d5ea35369bf21903ce  review/2026-12-19-independent/trace_N3_branch.npy
5f68d45a5ab515c457e982dbb1c51773ce5a6496fe90c6d51558ebfbc0662cda  review/2026-12-19-independent/trace_N3_com.npy
```
