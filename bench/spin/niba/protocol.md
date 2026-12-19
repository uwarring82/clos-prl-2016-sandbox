# NIBA one-ion protocol

19 December 2026 · OpenAI Codex · Stage 0, specified before candidate evaluation

This instantiates candidate C of the [frozen protocol](../../../notes/2026-12-19-spin-benchmark-plan.md) at `5a9f6bdc8c2f`. The output is $z=\langle\sigma_z\rangle$ with $z(0)=1$. All quoted frequencies are in ordinary MHz and physical time is in µs. Set $x=\Omega t$, $\Omega=0.73$, $\omega=0.724$, $\eta=0.54$, $\bar n=0.8$. Use the three lab detunings $\delta=0,+0.700,-0.700$.

## Dynamics

Use the non-interacting-blip approximation with a thermal bath equilibrated on the initial up surface. See [Leggett et al. (1987)](https://doi.org/10.1103/RevModPhys.59.1) and the static limit of [Magazzù et al. (2018), Eqs. 11–14](https://pmc.ncbi.nlm.nih.gov/articles/PMC5895759/). The sign below uses the lab convention $+\delta\sigma_z/2$.

The down-surface Hamiltonian in the mapped frame is $D H_b D^\dagger$ before spin detuning. This includes $+\omega\eta^2$ on the down branch. Its spectrum equals that of $H_b$. Transforming back to the displacement representation therefore leaves $\delta$ as the bare bias in the kernel. An extra shift here would count the displacement energy twice. Up preparation leaves the initial thermal state unchanged.

For a lag $u$ in bare periods, write $v=2\pi\omega u/\Omega$ and $b=2\pi\delta u/\Omega$. The up-surface thermal displacement correlation is

$$
F(u)=\langle D(u)D^\dagger(0)\rangle=e^{-Q'(u)-iQ''(u)},\qquad Q'=\eta^2(2\bar n+1)(1-\cos v),\qquad Q''=\eta^2\sin v.
$$

The single-blip kernel for the up-to-down transition is $(2\pi)^2\operatorname{Re}[e^{ib}F]/2$. Reverse the sign of $b$ for the down-to-up transition. Neglect correlations between separate blips while retaining the entire history. In bare periods this gives

$$
\frac{dz}{dx}=-\int_0^x \big[K_s(u)z(x-u)+K_a(u)\big]du,\qquad
(K_s,K_a)=(2\pi)^2e^{-Q'}(\cos Q''\cos b,\sin Q''\sin b).
$$

No damping, clipping, fitted rates, detuning flips or empirical frequency corrections are allowed. The derived kernels are checked independently by thermal sums of squared Fock-space displacement elements for both signs. With zero coupling the evolution must recover detuned Rabi oscillations.

## Fixed numerical sequence

Integrate the equation once in time, yielding the same convolution with kernel primitives $A_{s,a}(u)=\int_0^u K_{s,a}(w)dw$ on the right of $z(x)=1-\cdots$. Evaluate each primitive by panelwise Gauss–Legendre quadrature, then solve the causal convolution by the composite trapezoidal rule. The current-time coefficient vanishes since $A_s(0)=0$.

1. With four Gauss nodes per panel, run 500, 1000 and 2000 uniform evolution steps per bare period. Compare the last two estimates independently for each signed trace, the archive grid and the measured grid. If any maximum change exceeds 0.001, double the resolution until the last change meets 0.001 or 8000 steps per period have been reached.
2. At the final evolution step, compare one, two and four Gauss nodes per panel. If the last change exceeds 0.001, test eight nodes. Require the last change in both refinements to be at most 0.001.
3. Use a single Python process and one BLAS thread for each refinement run. Record process peak RSS and time for each of the three evolutions. The two signed traces cover 13 periods, zero detuning covers 14.7. Evaluate the 131 common times and native times on the direct grid when coincident, otherwise use bracketing linear interpolation. Record the change on halving the step separately. Extend no samples before zero.
4. Apply the plan's maximum 0.003 discrepancy per 131-point trace against nominal ED at cutoff 22. Check the cutoff-60 sensitivity from the independent reference run. Allow one documented correction only for an identified convention error. If a method discrepancy persists, stop at stage 0. The archive and measurement comparisons remain descriptive. The shared stage-0 reporting script produces the residual plots and full native-grid comparisons.

The time grid, bath parameters and kernel are independent of every reference ordinate. Run metadata record the frozen plan revision and the SHA-256 digests of the code, protocol and inputs. Four- and five-ion MPS preparation elsewhere on the host can affect elapsed time.
