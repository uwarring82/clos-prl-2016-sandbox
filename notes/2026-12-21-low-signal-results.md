# Sixteen phase draws resolve late spin fluctuations, with a conservative zero boundary

21 December 2026 · Claude (Anthropic) for human review · [Frozen protocol](2026-12-21-low-signal-plan.md) · [Frozen score](../results/low_signal/calibration/score.json) · [Audit](../results/low_signal/audit.json)

**The positive-signal benchmark passes.** All five four-ion endpoints, both two-ion null endpoints and both purity cohorts meet their frozen criteria. **The separate zero-boundary check fails on the conservative side**: at exactly zero signal the 95% interval contains the truth in 99.0% of batches, above the 97% limit, and its lower endpoint is never positive. The protocol, driver and scorers are unchanged from `edc6ac5`.

## Four ions · Coverage at 16 draws

Five detunings with 200 independent batches each, pooled with equal weight. D is the later variance minus the same batch's variance over periods 9–13.

| Endpoint, four ions | Intervals containing the truth | Coverage ± MC SE | Decline or resolution rate | 93–97% |
|---|---:|---:|---|---|
| Physical D₂₁ | 955 of 1000 | 95.5% ± 0.7 | decline declared in 93.1% | met |
| Physical D₄₅ | 958 of 1000 | 95.8% ± 0.6 | decline declared in 99.6% | met |
| Physical V₄₅ | 949 of 1000 | 94.9% ± 0.7 | SD resolved in 100.0% | met |
| Weak-signal D₄₅ | 952 of 1000 | 95.2% ± 0.7 | decline declared in 100.0% | met |
| Weak-signal V₄₅, SD 0.030 | 946 of 1000 | 94.6% ± 0.7 | SD resolved in 84.4% | met |

The plug-in variance of the batch-mean trace carries a positive noise term of 2.1 × 10⁻⁴, equivalent to an SD of 0.015. That is 9% of the physical variance at start 45 and 24% of the weak-signal variance. The cross-draw estimate has a bias of 10⁻⁵ or less in the physical, weak and zero cases. The paired contrast D cancels the noise term in both estimators.

Coverage by single detuning runs from 92.0% to 98.0% across these five endpoints, with a Monte Carlo SE near 1.5 points per cell. The decline at 21–25 is declared in: +57 kHz 85.5%; +257 kHz 98.5%; +457 kHz 98.0%; +657 kHz 100.0%; +857 kHz 83.5%. The smallest physical change, at +857 kHz, is the hardest to detect.

## Two ions · False declarations of decline

| Endpoint, two-ion exact null | Coverage ± MC SE | False declines | Limit | Result |
|---|---:|---:|---:|---|
| Null D₂₁ | 94.9% ± 0.7 | 2.4% | 5% | met |
| Null D₄₅ | 96.3% ± 0.6 | 1.8% | 5% | met |

The lower endpoint is positive in 2.7% and 1.9% of null batches. In the unmodified two-ion data the true D₂₁ in units of 10⁻³ and the declared fraction are: +57 kHz −3.3 with 6.0% declared; +257 kHz −10.6 with 42.0% declared; +457 kHz +7.4 with 0.0% declared; +657 kHz −1.2 with 3.0% declared; +857 kHz −8.5 with 92.0% declared. Those are real changes of an oscillating stationary trace. The synthetic null separates them from estimator error.

## Mixed purity · Y at 40 intervals per period, 16 draws

Two thousand independent batches per cohort.

| Cohort, +700 kHz | Y coverage, grid | Y coverage, continuous | Wilson 95% | Quadrature error | Inverse bias | Single-draw CV of Y, exact | CV of X, sampled | Result |
|---|---:|---:|---|---:|---:|---:|---:|---|
| Two ions, cutoff 22 | 94.3% | 94.3% | 93.3–95.3% | 6.7 × 10⁻⁹ | +0.11% | 11.4% | 20.3% | met |
| Three ions, cutoff 12 | 94.8% | 94.8% | 93.7–95.6% | 4.6 × 10⁻⁹ | +0.05% | 7.5% | 17.3% | met |

Averaging the second phase vector analytically (Y) roughly halves the single-draw scatter of the two-vector estimator (X) at equal propagation cost. Student coverage at 8, 32 and 64 draws lies between 94.5% and 95.6% for Y. All ten joint cells and both cohorts reproduce the continuous purity of the earlier studies within 10⁻⁹.

## Near the boundary

| Window start | Physical truth, RMS SD over detunings | Physical resolved | Weak signal resolved | Zero signal: coverage | Zero signal: lower endpoint positive |
|---:|---:|---:|---:|---:|---:|
| 21 | 0.057 | 100.0% | 83.2% | 98.4% | 0.2% |
| 33 | 0.045 | 98.1% | 83.8% | 98.5% | 0.0% |
| 37 | 0.041 | 99.4% | 85.8% | 98.6% | 0.1% |
| 41 | 0.043 | 99.4% | 87.3% | 98.3% | 0.4% |
| 45 | 0.047 | 100.0% | 84.4% | 99.0% | 0.0% |

- **Weak signal.** A true SD of 0.030 is resolved, with a positive lower endpoint, in 83–87% of batches. Its interval covers the truth at the nominal rate.
- **Zero signal.** Coverage is 98.3–99.0% and the lower endpoint is positive in at most 0.4% of batches. The signed estimate is negative in about 55%. The mean interval width at start 45 is 6.3 × 10⁻⁴ in variance. The first-order jackknife overstates the uncertainty here, as the protocol anticipated.
- **Consequence.** An interval that contains zero supports an upper limit on the variance and nothing more. A positive lower endpoint is a safe statement that fluctuations are resolved. The boundary failure limits power, since a small nonzero signal may go unresolved, and it does not produce false signals.

## Controls

- The first draw of every cell was propagated again with the matrix-free Chebyshev recurrence. The largest deviation in norm, spin, lag traces and integrals is 10⁻¹² against the limit 10⁻⁸.
- The [audit](../experiments/low_signal/audit.py) rebuilds every frozen check from the part files with NumPy alone. The largest difference from the frozen score is 10⁻¹⁶.
- It also regenerates batch 0 of four ions at +657 kHz from the seed rule, evolves the 16 vectors spectrally and recomputes the cross-draw variances, both synthetic controls and the delete-one jackknife with explicit loops over draws. All 31 stored statistics, with their estimates and standard errors, agree within 10⁻¹⁴, and the 16 integrated overlaps within a relative 10⁻¹³.

## Limits

- The calibration cases were chosen with knowledge of the exact answers. The criteria are pointwise across windows and correlated across tests. They give no simultaneous coverage.
- Coverage holds for four-ion phase noise at cutoff 6 and 16 draws. Five ions have a different noise spectrum and no exact truth. The archived five-ion ensembles suggest a similar per-draw noise level, which is an expectation.
- Pooled coverage can mask detuning dependence. Single cells range from 92.0% to 98.0%.
- No five-ion propagation was run. The production boxes, draw count and windows still need their own freeze.
- The private scanner configuration was unavailable in this workspace.

## Execution and reproduction

[Protocol receipt](timestamps/2026-12-21-low-signal-plan.tsr) at 06:46:11 UTC → receipt, archive replay and ten deterministic tests verified at 06:58 UTC → all 120 parts at `edc6ac591b89`, first start 06:58:51 UTC, computation end about 08:37:01 UTC from host clocks → frozen score after the last part. No partial result was scored or inspected. Two processes with one BLAS thread each on two cores, 3.25 CPU-hours in total against a planning budget of 24. Peak resident memory of a four-ion process was about 0.7 GiB. No part was interrupted or retried. Anthropic cloud workspace, Linux x86-64, Python 3.13.18, NumPy 2.5.3, SciPy 1.18.1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=experiments/low_signal
python -I tools/verify_notes.py 2026-12-21-low-signal-plan 2026-12-21-low-signal-results
python -I "$p/run.py" score results/low_signal/calibration > replay.json   # compare numerically with score.json
python -I "$p/audit.py" > audit.json
```

## Bound files

```sha256
f8898eccb4880775ff422b489e6c722cee621608d25179ea446a25db60c5792d  notes/2026-12-21-low-signal-plan.md
70b4cc10283a7bcbbee596beb9fba52d3bcf8098d2eec25b0582014a0bd56917  experiments/low_signal/run.py
e26d8bf7985ecf24b63a257869d3f648a9f803d9250d04745e4fdeac0f3b090c  experiments/low_signal/dynamics.py
9390d92fcd246d728f834646c68b4218f4f6adea5f76fe2efcad675643fd28c8  experiments/low_signal/spin.py
71d156c2bd660364845cef886182c72068c2eec8c8e57098daa2f5d1e5eeeaeb  experiments/low_signal/purity.py
1ecb1f99d2462b67c9637b86f0bfc0fe48be4d7185baeb0ab411ac1f39210ae6  experiments/low_signal/operators.py
b8cd957e1f00bc3e60ffc3fc13ad4b337a044cc7a13e926a8b37e6d20eae724e  experiments/low_signal/audit.py
e51e3f85e6859da58fccaae0c5d67112150cbd0a16b50b0f4e37d6b811c62272  results/low_signal/calibration/score.json
205109edc80bcd3bb79570bfae265998024b4fdd78206de9dc9dab7092618d8c  results/low_signal/audit.json
cdcdbd11dd69d9aca23a36cbd4ab584747f341b097d63bc5743500874e9ab6fe  results/low_signal/calibration/n2_257/part00.json
659d3f6a9c684ac0bf2ccf09f76528ac2fa60973354d736d46f870fbcd93267d  results/low_signal/calibration/n2_257/part01.json
179da52ecf58f3c5ec43d9eae18060a322a9e3b5e7e7cd54f19849e1981fdcd5  results/low_signal/calibration/n2_257/part02.json
bad7f38d9299c4e82c0e9112e5cbb693a318895afa2f727d15dc41ddda478ae1  results/low_signal/calibration/n2_257/part03.json
e4fd2a422948df051f6a15f5a12b41ace12782af638e49922e2af6430ba1688d  results/low_signal/calibration/n2_257/part04.json
b02065fe74cb952cf230444c7981b71492ad05e7bcff0775e34413473df3a08f  results/low_signal/calibration/n2_257/part05.json
a53f91c2c70717383323a040da39ce0cee539f7d0aeb47662bfdb3f243b4acaa  results/low_signal/calibration/n2_257/part06.json
8a50e9b05cdd146f797e55a42547eec7b94d90dc0dd41347235f70cdc6865c00  results/low_signal/calibration/n2_257/part07.json
5f19bf0529208929fad10e3aaa54cef96ab7a8fff1d71c3985ddd64bdecd47e8  results/low_signal/calibration/n2_257/part08.json
548700e250f36b58175ca2b2bf5bc867bb396600fcd94050dff2c587e8d03a37  results/low_signal/calibration/n2_257/part09.json
daa7a8011ee36ed461df33a5ac367df422bcb2209daaa66182483ba191afd2b1  results/low_signal/calibration/n2_457/part00.json
42398e17265c65451423c00814a063e17fbf8203cb70e82421692e3b01c7216f  results/low_signal/calibration/n2_457/part01.json
6329d990857da51658c8087c56721808ec02121767c8568a65261ed36d2e759d  results/low_signal/calibration/n2_457/part02.json
11ebbf49a63455fccd5c58cbc4e4a2557e088f71d7f5c72f330aeac0b367b7cc  results/low_signal/calibration/n2_457/part03.json
a3d1442c990619139eed0ae79f42f8d5557be81bd4f9cbd4f7798849e282b2c9  results/low_signal/calibration/n2_457/part04.json
f87dd8a0c2b095d7a44c1a4631f455eb9c81599890f960efda6685e6ea255c99  results/low_signal/calibration/n2_457/part05.json
e33988fab728a25dada88afe5263b3c6c1a32702097207cc39fe1f09c24460e5  results/low_signal/calibration/n2_457/part06.json
f91a021dd362373133b37557ff20548f10ea3eb4950b5c3f43d3904ee3b285a4  results/low_signal/calibration/n2_457/part07.json
97f671f6f52fdf7d0bf314c7a55780584479d8bc919a5fa9059b781e4628fff3  results/low_signal/calibration/n2_457/part08.json
f6d57557887b6ba42d327fba348c7fb7517d7e5ffc058dfb6590a3b3addc38bd  results/low_signal/calibration/n2_457/part09.json
23edd68f8b3250b17dc406433313667ed88bc089422d5ecc05ba6e9287a228aa  results/low_signal/calibration/n2_57/part00.json
32c5d59e51ac07efd9aeab8c15aa55e432c87b52cd73988f5e5fba0e9451c887  results/low_signal/calibration/n2_57/part01.json
8ee6a62a6e8fad629711ced4dd05651c7bef2563781cab356255055b1854003d  results/low_signal/calibration/n2_57/part02.json
b82450620faf8cbd91b36cd3833a13eae2ac43185c9ed755be43a2915cd7ad72  results/low_signal/calibration/n2_57/part03.json
2c7a11c421d4703a8d28aa1831ecdf6e838212878c128cfecc4be176e4611d34  results/low_signal/calibration/n2_57/part04.json
06f1d2742802c7fcdef83487d023397fc9a53cd7d7a8170ec2605c657a00e64b  results/low_signal/calibration/n2_57/part05.json
2ba9f5b983a0dc32906c846baf93fbddae74c25c22534068d1d578c7e1f40e15  results/low_signal/calibration/n2_57/part06.json
3ec98969a5f7ac6c770894a9436f70a78944522bec2dfe97e5657001ff57bfff  results/low_signal/calibration/n2_57/part07.json
f570b0d55ee1b99a30fe64f381d96b28737d8e42698e1bb28d68b1d8a3febf52  results/low_signal/calibration/n2_57/part08.json
9ebfb7738c277444c40020e8abee504f44f02d88b5fd88ac23ee61ff03d5804a  results/low_signal/calibration/n2_57/part09.json
64390c6a4be11638c97d4bbf3dd6e38b1749d16e5cd83053a1d066a7d637adf1  results/low_signal/calibration/n2_657/part00.json
4c8e070ef8efa96d5e53e8d7f6fce330e4e7a833bd3ed5a112005baad024956e  results/low_signal/calibration/n2_657/part01.json
4c46f21f6cf954988e2f55ba459965c8242151176f11d10c98f4d784a0239f7c  results/low_signal/calibration/n2_657/part02.json
35979aa670783cad331176574cd318d8a089fd363f866372417b881eb16571f4  results/low_signal/calibration/n2_657/part03.json
49e8ba97e1ef2996e726568b6d1168e7cf564bb29fa21632847b11f6c0d89b11  results/low_signal/calibration/n2_657/part04.json
4fa6ed8f73d961ee6cb9155d937ad44425ca256b47a1f73b1b122a84a66440cf  results/low_signal/calibration/n2_657/part05.json
9894e1413893c2b6e99ce372e30975ff863d4bd2f38bbb9ba529c6fb1315085d  results/low_signal/calibration/n2_657/part06.json
7202a765a2ef2afa750b5ec5f7fc462877878017e4eb46dd02b4affcda9f1525  results/low_signal/calibration/n2_657/part07.json
53d11f23dcedd2c10e1b84c1a05d5f6fdaedb2a3c18792a0582def8c72d455a3  results/low_signal/calibration/n2_657/part08.json
70455b2ad224147038643057e7fb5a817d96ad4a4f2321fb4ba28ee73a78244a  results/low_signal/calibration/n2_657/part09.json
ae7cc00e01b844e22185e202af7d526c6e734b2df35bcb8c95e8202fbcbb8f66  results/low_signal/calibration/n2_700/part00.json
43785a736fe5c3730b913f954f04c9da0dcffa89e76f20eda843e5993c8c9e49  results/low_signal/calibration/n2_700/part01.json
f1000379156028d100719435f2622f815793c99bc8c153074ea01222b3c00184  results/low_signal/calibration/n2_700/part02.json
32176c00b4acc3de502c2bb964353e4d5e0ef0a3c44554d44eced7d68369c04d  results/low_signal/calibration/n2_700/part03.json
ba3f9969fbf90dfc4be2e99de98d0d43d961997915fd1fde40a5dfec3611c196  results/low_signal/calibration/n2_700/part04.json
686b8330968cd601ef54ee515dc864027caf05a2731bdac0f33775459b884aa5  results/low_signal/calibration/n2_700/part05.json
cc1aaa78e6b917092a26dac300b8ec1ee905539bb1b065ac4311b8c39696f0e1  results/low_signal/calibration/n2_700/part06.json
326841eaec2842864c711caf897cbe138f2205160d135ece30f252c21373d3b7  results/low_signal/calibration/n2_700/part07.json
0d0156170838f48417c7180c2796172e8e9e86fbcb8f31389270ac1b9b02c02b  results/low_signal/calibration/n2_700/part08.json
4190213831f77f19794c85e3207ec74c8f7b714245bbfb2a266a69273c023d17  results/low_signal/calibration/n2_700/part09.json
c9994925b09f6aa7610d2eb3a452f4c2b687de42823eca16df0cae6a30cd85a3  results/low_signal/calibration/n2_857/part00.json
d3bc066c24bc9def7dfcb7e3955b4406def9bcbb4cb678caa8c48f1f627f5b01  results/low_signal/calibration/n2_857/part01.json
8f05e239699c7fc30df795c5a2977303e04433a048bb3a93c6a412701e46effa  results/low_signal/calibration/n2_857/part02.json
56941d88be4800d2e4ab6821d4f708c98b45d562330df94d13effb06629b838f  results/low_signal/calibration/n2_857/part03.json
6a946f1526fc185ea4af03c45d9da9f5178738a141e71e0d570b4d62b9af7f23  results/low_signal/calibration/n2_857/part04.json
b4a8cde8c01919bd855116882d2bbe831431204e89f061dc02c73849c8d27fae  results/low_signal/calibration/n2_857/part05.json
692ebea590f86bc1037c489ab28d42d63824d2be7a364ca65d321e5973fe1929  results/low_signal/calibration/n2_857/part06.json
69f4c4929a62759cbfc269c121488d70b6573db754238fa32b5dd502a756c929  results/low_signal/calibration/n2_857/part07.json
a993ec3bfa37c8fc314c3f58973c67968dfffc52d83a1c8f8216fca2140fa2f2  results/low_signal/calibration/n2_857/part08.json
b3dc75dfd14f9776dff8d9bbddf367c8325e9b40e932bbca73f595f0e87817aa  results/low_signal/calibration/n2_857/part09.json
0ee62efb556bca4271b91c1e06c48c96b247e16463641c0a389eead8947941e3  results/low_signal/calibration/n3_700/part00.json
1ca8fefc76c51a0b47f80d6b166071347b654896640b261716aa77d16228f982  results/low_signal/calibration/n3_700/part01.json
551497766c11ca60b8ec223909bccda8553b568782fc4d544d42e5d43e45b9d6  results/low_signal/calibration/n3_700/part02.json
beec3ceadf7aad692604fadbeec1946e62befdfbacd4cfd8bc801dab5877061d  results/low_signal/calibration/n3_700/part03.json
f142c6c6cd676b1e75b71eaf3b4d94f4f08506c98efbe3aa1c993b8d064a60a1  results/low_signal/calibration/n3_700/part04.json
36632d1a4edcc733c67bd0109c3a7b25940b9cc272d62f57b57e52c56ea517ae  results/low_signal/calibration/n3_700/part05.json
9aef86565e29607274fd26605637d25725b845d757d3b967d5d6ad2a44fd7962  results/low_signal/calibration/n3_700/part06.json
ce56e26a7d830328b1693a4e8fa6cf951543a5de72910df854b44c0cc12fe3c9  results/low_signal/calibration/n3_700/part07.json
dd53284934c2a296258680a2de6f65ff6c6c0b3b56ead8a5f84f5a784db7f07f  results/low_signal/calibration/n3_700/part08.json
6df4bbd092f54c780372ddc8c12550d9b6ceb1a8d1b3b6c952f458b26337a935  results/low_signal/calibration/n3_700/part09.json
631abf111bed889144e93b9d97cee160b512e3923b6e577cc078ef395df4dce0  results/low_signal/calibration/n4_257/part00.json
56f62e7c1f2454551339d7b89c3503790411a8aa1a6a8fdf18dd71d8bf07479d  results/low_signal/calibration/n4_257/part01.json
2ce6089cb3382acb2859f8251ce6a968a0b5aa237e99ca28122f589902033699  results/low_signal/calibration/n4_257/part02.json
45b3cfa70076ec73a0978544ad38b9577d3198b0e15c91667ef5ea58de5f476c  results/low_signal/calibration/n4_257/part03.json
8c5d10e8bc11572ea5c759045e1111406aac64323618b1e007e7b203d408e7b2  results/low_signal/calibration/n4_257/part04.json
61fc609e09a371e6a8b89f41d02cdfaf9a823d479eb30d31cc2fab65c8b65cb4  results/low_signal/calibration/n4_257/part05.json
d40bf994cfde57544f09c91af2b7c27623498632ba1c3ef5333378effaf428cf  results/low_signal/calibration/n4_257/part06.json
d8a170242f15b51eae37787b55c0a1c9580ad964337c39da200b8a431860598b  results/low_signal/calibration/n4_257/part07.json
6af0477bfe0c26cd232b538344b36eb12cd3b762cf4fc397721b6a024ab9791e  results/low_signal/calibration/n4_257/part08.json
5b2277f83b63231b3813e4d16b9a70f6446aebed2b732f6f8af6fb0ffbfcc73a  results/low_signal/calibration/n4_257/part09.json
1686ad2990547978e9b14af5196df8dce14c7f0fb05ff71ae31f38a8f97a34f0  results/low_signal/calibration/n4_457/part00.json
0fa57e63f66625a5b275b9c7f09f685824112b58ba1fdb23036861ed46cd04a1  results/low_signal/calibration/n4_457/part01.json
fd1683f660135aee78bd02111d9b860a1b46b57519973057108f1428aef3469f  results/low_signal/calibration/n4_457/part02.json
3be1c5ccb5abcc944f13143364ef06bab5be501f58937022ff950ad39bd31878  results/low_signal/calibration/n4_457/part03.json
d758839ce3addc86bae0b577cdbcb8a58d0c649cb36251965503bb4085c7a2ba  results/low_signal/calibration/n4_457/part04.json
872ff4fc8e4dd28b6763c96a6bbbfa4d2ba4a2e09622636fa7cc7d12c413b0aa  results/low_signal/calibration/n4_457/part05.json
08a0e7f7818cf55f4fccbcf8423e7f6a867c79716bde009911a7a9ece9d85358  results/low_signal/calibration/n4_457/part06.json
f7cc1e6a43b817b1c07a16a77dfab5a04f7e865d44cb220adbe1b41aa9be2d89  results/low_signal/calibration/n4_457/part07.json
332de2fa613ce6beef08cd1222f96b2572d7263059d8b0bd243fa0361159e9b6  results/low_signal/calibration/n4_457/part08.json
524f6d89a0b14f60fbdd969ed5c399d1bde2cf666fa1f9660e64a38e2082eeab  results/low_signal/calibration/n4_457/part09.json
339f8ba2eedd3d71df4c9a82367c0498fcf15174d95c1ecaaeeb90736e49b7ff  results/low_signal/calibration/n4_57/part00.json
d3b4f045d75c5ca3b8dc52df4a81a7b885ac6fc7474f22b0d1e8feffa984d8cd  results/low_signal/calibration/n4_57/part01.json
11aa863e5b56a69f5e31610cafe79f8243a0635c089b45af24846a4aa89935f7  results/low_signal/calibration/n4_57/part02.json
9e9004cec29d7d76607831e01d6e5cefbeb0a8c7bd63b6d59339017724b38222  results/low_signal/calibration/n4_57/part03.json
ad397e3295202a1c8cd86fdd016be006f978b8b90cfe203f533c818216b2700f  results/low_signal/calibration/n4_57/part04.json
c9d98f97b8af5ff7bb986cb96392c2a0b945dc1b0eb8898d86c26d1e41ac68f7  results/low_signal/calibration/n4_57/part05.json
956b79fb1345f21d877fd6346a36e28257fe5ce06d38962feaec6ece69485df5  results/low_signal/calibration/n4_57/part06.json
a316420ec8ea8393adfe4a5de2160e73a196efa527caee97790a0bf18d3a8c73  results/low_signal/calibration/n4_57/part07.json
fab23e0a407c880b47a6db6d9dc178aea20fc72a06bb89a5094625902d29562c  results/low_signal/calibration/n4_57/part08.json
0b753c4b89d83ffa3858e7438e6021a437a1458e15dcf4c1f0eb8c7a82840dfa  results/low_signal/calibration/n4_57/part09.json
2296522e7806378f3b99daa3e57d4bfeebca5cf5abe5b29c9cd48e32478164fd  results/low_signal/calibration/n4_657/part00.json
7303fa9ae472221195cb5a6d6c9222a6a82b80c4f8f44361878d5b70ee81ab8f  results/low_signal/calibration/n4_657/part01.json
e95cf1f22d2804760fc32c23ac21035c8978227dc82c655024fe0470bf003f0f  results/low_signal/calibration/n4_657/part02.json
cdd9e93268b7c0c284ac835c8547d4c7bc3c24d9b8b628d86612d509f8773a8e  results/low_signal/calibration/n4_657/part03.json
bfc6a9de10a4d486592872a387fd266c6676815e42df2bf295638a6a101ce38e  results/low_signal/calibration/n4_657/part04.json
9ec16b9c8b2cbcbc878cd8de11d2d2381ec5200d4295054f4776596695b343c3  results/low_signal/calibration/n4_657/part05.json
e727df465cffe0c8720baa0da8432a9eaceb1ade6194e777e90598f07050ce75  results/low_signal/calibration/n4_657/part06.json
8f17a6166f7b896630c41d325e01969dd7c7eb98c2b22a159ca8dc14e15526fe  results/low_signal/calibration/n4_657/part07.json
d11ca273fc3a8c5f50c84320e2cc78e0dd248c18987585705f98122c9fcc7281  results/low_signal/calibration/n4_657/part08.json
10b9df0a4e58f18553f712530d357357db117a933719cbf5d11b44f7f982601e  results/low_signal/calibration/n4_657/part09.json
c13e7f2838d2c1d904a1f2d25c18051abb0ad84638e82d62d111d92c30b26ad0  results/low_signal/calibration/n4_857/part00.json
39687a3e32aa9c9891f906f99676d3abe7211bb0aa0f7f530684ccd78f79dee2  results/low_signal/calibration/n4_857/part01.json
007764933cb1a188938f9dc329af82574cf80103303ed3323324543ac8169751  results/low_signal/calibration/n4_857/part02.json
5bb2ad4da45d1082d77d0f4fe5dc57b87fdfbe66f3339594bb54b44c31c4cb19  results/low_signal/calibration/n4_857/part03.json
064200d2f18e831af8fc077461000d0b7c8cbdf693870aaedbdfd08e64b0be96  results/low_signal/calibration/n4_857/part04.json
f6f1b20d7033a8b07434df5829d7978d5dac079c571c5e748ec82f69bb62606a  results/low_signal/calibration/n4_857/part05.json
70771ff813033f0c06d1f5e821adea8a9eaa1f0a38f417c6000d5649946ecc07  results/low_signal/calibration/n4_857/part06.json
2ad8a449a2a813cae279667bd74e78b14ba2f0c3b088ee983b78bd2c6b39a4da  results/low_signal/calibration/n4_857/part07.json
f2bb4f84d3e63d6fbc92f07e7121034e67c96ee63859a4edef4fde27b173d788  results/low_signal/calibration/n4_857/part08.json
a1a4a9bcb838201c58d51500c4fd7cba9e6f6da888fe8382d5aee9c47d3e6df1  results/low_signal/calibration/n4_857/part09.json
```
