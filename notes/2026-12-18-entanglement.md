# Which mode shares more entanglement with the spin?

18 December 2026 · OpenAI Codex prepared this exploratory calculation
for human review on `concept/spin-mode-network`, extending `0364d79`.
The [previous note](2026-12-18-network.md) fixes the comparison times,
Hamiltonian and spin convention. The mode ordering was observed after
inspecting the simulation. These diagnostics require a joint state.
The spin trace in [Clos et al. (2016)](https://doi.org/10.1103/PhysRevLett.117.170401)
alone cannot determine them.

## Two ions near the first comparison revival

Use **Compare revival** in the [explorer](../explorer/README.md).
The frequencies are 0.707 MHz and √3 times that value, the drive is
0.95 MHz, the detuning is zero and the occupations are 0.3 and 1.0.
The spin starts up. The equal-mass end-ion couplings follow
[presets.py](../explorer/presets.py). Each oscillator includes levels
0 through 20. The columns count bare Rabi periods.

| Quantity | 2.95 | 3.00 |
|---|---:|---:|
| Mutual information, spin and mode 1 (bits) | 0.178082 | 0.177075 |
| Mutual information, spin and mode 2 (bits) | 0.226045 | 0.241124 |
| Logarithmic negativity, spin and mode 1 | 0.045509 | 0.038135 |
| Logarithmic negativity, spin and mode 2 | 0.010012 | 0.011852 |
| Logarithmic negativity, mode 1 and mode 2 | 0.002920 | 0.003060 |
| Logarithmic negativity, spin versus both modes | 0.318671 | 0.340917 |
| Formation lower bound (ebits) | 0.115459 | 0.130583 |
| Formation upper bound (ebits) | 0.493864 | 0.522504 |

Mode 2 leads by mutual information and mode 1 leads by logarithmic
negativity at both samples. This ordering also holds with cutoff 10.
The joint logarithmic negativity increases while the strongest spoke
weakens. The formation intervals overlap, so they do not establish which
instant has greater entanglement of formation. The table rounds the lower
endpoints down and the upper endpoints up. All numbers are conditional
on the finite model.

## Definitions

For a pair, first trace out every other subsystem of the thermal mixture.
For the spin versus all modes, keep the full state. Use [Vidal and
Werner](https://arxiv.org/abs/quant-ph/0102117) logarithmic negativity

$$
E_N(\rho_{AB})=\log_2\|\rho_{AB}^{T_A}\|_1
=\log_2\left(1+2\sum_{\lambda_i<0}|\lambda_i|\right).
$$

The eigenvalues refer to the partial transpose. A positive value certifies
entanglement in exact arithmetic. The [positive partial transpose
criterion](https://arxiv.org/abs/quant-ph/9605038) is inconclusive in
general when the value is zero. The joint value cannot generally be
reconstructed by summing spokes. Neither a large gap between joint
and pairwise values nor a sparse graph proves genuine multipartite
entanglement. Entanglement is a subset of nonclassical correlations.

The formation bounds take A to be the spin and B all modes.
The [two-qubit solution](https://arxiv.org/abs/quant-ph/9709029) does
not extend directly to these multilevel modes. We retain all levels of
the chosen cutoff. Write the state as a mixture of pure states obtained
by propagating the initial Fock configurations with their normalized
thermal weights. Its average spin entropy bounds the minimum over
all possible ensembles from above. Concavity bounds it by either marginal
entropy. For the lower bound we combine [conditional
entropy](https://arxiv.org/abs/1203.4719) and the partial-transpose term
in [Chen et al., Eq. (13)](https://arxiv.org/pdf/quant-ph/0511155#page=3)
for a qubit coupled to a system of dimension d. Set
$x=2^{E_N}-1$ for this cut and let $h_2$ be binary entropy.

$$
\max\left(0,S_A-S_{AB},S_B-S_{AB},
h_2\left(\frac{1-\sqrt{1-x^2}}2\right)\right)
\le E_F \le
\min\left(S_A,S_B,\sum_k p_k S(\rho_A^{(k)})\right).
$$

All entropies use base two. A pure initial bath makes both bounds
coincide with spin entropy under this unitary model. Logarithmic
negativity is a separate quantity and can lie outside this interval.
The shading represents bounds at calculated samples. It excludes
cutoff and experimental errors. A value smaller than 10⁻¹² is suppressed
as numerical noise in the diagnostics. The display threshold for
logarithmic negativity is 10⁻⁹. Neither threshold is an error certificate.

## Cutoff sensitivity and replication

In the [two-time cutoff comparison](../explorer/entanglement-cutoff.json)
at three periods, raising the three-ion cutoff from 6 to 11 changes the
joint logarithmic negativity from 0.238472 to 0.237655. All six pairwise
values are unresolved at 6. At 11 a weak spin–mode 2 edge appears
(0.0003164). Even its presence is cutoff sensitive. The three-ion browser
preset uses 6. The two samples provide no uniform convergence bound.

The [reproduction commands](../explorer/README.md#build-and-verification)
use the pinned Hamiltonian and leave the prior reference data intact.

- The three supplemental caches contain 261 samples each. Replaying
  polarization and total mutual information matched all 783 cached
  samples within 10⁻⁹. Generation took about 0.20, 39.40 and 36.10 s
  respectively with 1, 4 and 2 single-threaded processes. The cutoff
  comparison took 55.54 s with two BLAS threads.
- Sample indices 20, 59, 60, 130 and 260 in every preset agreed within
  4 × 10⁻¹³ between the browser solver and complex SciPy for the new
  fields. The tests include pure and mixed states, complex phases,
  a classical copy and a GHZ state with identical pair marginals, and
  two entangled three-level systems with a spectator spin.
- Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0 and Node 24.24.0.
  Twelve Python tests and fourteen JavaScript tests passed. The batch
  generator passed its self-test. Offline Firefox checks covered all ion
  counts, a pure preparation, linked cursors, exports, layouts from 320
  to 1280 pixels and all three network views.

## Files bound to this note

```sha256
511e08fb32a28f831d18c5f660de418c96e85f6b254ab7f1c56a493944604691  numerics/clos_ed.py
7f993de4c2f91d29f2854a6296b0bbf8b559ed204872f71186581eb25a67c3d6  explorer/FIGURE.md
03899e40a018f6ed838581149f9c66e9e94fdaa0a3099ec82adbd66730f87911  explorer/README.md
c7c6a8eb1c88a6c05fa9cd708e0d24a2af6e08b2e6f1beb3dd02dc919cf90630  explorer/app.js
d5d2f7e47ed7155f2e875e1fc2d3972dd70ba5b0a5cf8f197598626f75b7c46f  explorer/build.py
6feac66c567fac42e64369cf07adf5ad1c7e4da82f8b4e3dd7828627afe20982  explorer/check_entanglement.py
ef7d70d4e97bffd4d2bd166f56c72de3897f17cea06dc3cdcef6cd48591ce2a7  explorer/check_three.py
3ceabb65ffb9fd7d9f699c8f5d1e172bec9ae65f3a022b22fb41636c2a9044ce  explorer/check_ui.py
38eedc784ffb91910c1c1a3d7c5e8f66ab4cba19aafa9dc73c56b07dc82da733  explorer/compute.js
2bc96ccf4103fb68fe093cb92d5a496a69a566f518817ed95033c48fed1802d8  explorer/convergence.json
439dd38ae043ca66bb07e3848f19024cca6f51bc3bbc94d9424b831e407c9007  explorer/convergence.py
ef946f1dc6994588e5952473437d61ccf59c543012916148d81dc995ca0b4a5a  explorer/eigen.js
eb4c1c5658c1b09ab057b3e64af6ccb9283a4719b768c6a70204c56db1c7bb4e  explorer/eigen.test.js
08cffb4ce629efe0f84d37f649915992dfc80601dd7e0ef894ed207ed5aecb2d  explorer/entanglement-cutoff.json
3bb83267561be4fc8c6e7352b6d69abe238e2da3ed1d32bac297412bb7cd26e2  explorer/entanglement.py
0106cb68968c5a44acf495f688e411f2337cccf9b02c0581647961cd8f6d6cd7  explorer/entanglement.test.js
c7dde45127c0bc9be6b8b3582d33985a78d3b27b1543cf338627fcd9bde719c9  explorer/entanglement1.json
58b85265da3b9767a186c3cb9e4daf3e1e48d16473d08c5c5a9120db4674189b  explorer/entanglement2.json
ddfe740532e0e4825d23c5a337bfce6ab6018769a83b0aaf15fc4d127609c145  explorer/entanglement3.json
b69db0d7c9408134d64a6e8b5c13f0cf52c10899a8d9006d21489b77803b02c1  explorer/entanglement_data.py
c7b42e94847a95b1cd4ddaa340b470d12dbd27bc9cc40eee1e2f0ee385a1f96c  explorer/extract.py
faa088eca96408b1378e5fc0eea128b0fa2d2273f4200807423f55e9929cc4b5  explorer/figure.json
1d4bd9da7f98b3df87b2715fa9269976eedbde6d67b5a764a77c08de10542aa2  explorer/hermitian.js
6edc85e899401699c05ef04ec1541ede8d636122da2e4205d3bfe06adfdee34f  explorer/hermitian.test.js
21a84cc602e7ea0a0fd149ef68c40af5d0985af379f2c6d6c374bf972bcae0ab  explorer/highcut.py
cba69dad72d12712330767f51adac6e016cb74978d1ed983d12d373a7f8d39a1  explorer/index.html
8459b0a17bfcf779c13a55d8a30b71596a2a0cc79d3b332b499ce0de8d0abc01  explorer/preset1.json
286a7dcdfbef90380fc22fcce6a214c978622907005edb79e529f79be489045c  explorer/preset2.json
c59b9b74740a3cf3a60226ef10fd6ac9be16bc2ad8b5f331cf3dd1932bbe647b  explorer/preset3.json
f286764e65eb75a38573605bbe5dba2e8316c9c70174d788000450834c2065c8  explorer/presets.py
30bf11dd08231427de87eee2ab8bd4fe0eea9b51752f56f1de238e600de9e784  explorer/reference.py
adf7d8cf5312dd712ea374ad5700bef4657cf6fbf10a7fd8434418221f5d5f69  explorer/shell.html
b60be65354500fce644f2533d2854365ff167dac83120d87e910be984f1faf96  explorer/solver.js
7ca39c0a225f6d4090a6a833932f168c5456626855069e500016bf05f10e39f7  explorer/style.css
22bbee02429ebe91c00026ed7681998475fdb9544f049137c40b155effcdc3ff  explorer/test_entanglement.py
db09e83ce9c230fa0148bb0c4f010f828983f95f767b213d9243da272fda22b0  explorer/test_reference.py
c276a3ce9d2e7dfef8321483f4a54ee17d62d61d48ff1dc6c31f201394a05e17  explorer/three-check.json
1c1da0d015b63c6f5b9c6972db3dee7998114225712ef6e66ebf6f10bbb1e5dc  explorer/worker.js
```
