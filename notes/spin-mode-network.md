# Which modes remember the spin during a revival?

18 December 2026 · Concept for discussion · Based on sandbox `d9a2e69`

Pick two times on opposite sides of a revival in Fig. 2(a) of
[Clos et al. (2016)](https://doi.org/10.1103/PhysRevLett.117.170401).
When the fluorescence gives the same intermediate $\langle\sigma_z\rangle$,
does the spin share information with the same modes? And which transitions
are changing the spin population at each instant?

The first question calls for a correlation graph. The second requires the
phase of the joint state relative to the Hamiltonian. The experiment
recorded the spin projection. Both views below would be **model predictions**.

![Three ideal states. The spin correlates with one mode in A and with two in B and C. B and C have identical correlation graphs but opposite instantaneous spin-up slopes.](spin-mode-network.svg)

## A thought experiment with two phonons

The $2\omega_1$ and $\omega_1+\omega_2$ labels in
[Fig. 1(b)](https://arxiv.org/pdf/1509.07712#page=2) suggest two ways
to accompany a spin flip. Let the common branch be
$|u\rangle=|{\uparrow},0,0,0\rangle$. In the spin-down branch take
$|a\rangle=|{\downarrow},2,0,0\rangle$ or
$|b\rangle=|{\downarrow},1,1,0\rangle$. Choose their phases so
$H_{ua}$ and $H_{ub}$ are real and positive. The panels show

$$
A:\ \frac{|u\rangle+i|a\rangle}{\sqrt{2}},\qquad
B:\ \frac{|u\rangle+i|b\rangle}{\sqrt{2}},\qquad
C:\ \frac{|u\rangle-i|b\rangle}{\sqrt{2}}.
$$

These are ideal test states. No trajectory, thermal preparation or measured
edge weights are implied. Mode 3 is a spectator in all three states.

**A versus B.** All three states have the same reduced spin state and two
phonons in the spin-down branch.
In A one mode carries the full spin correlation. In B either mode
individually records the spin population, but only their joint state
with the spin retains the relative phase.

**B versus C.** Any pair omits at least one of the three subsystems
that distinguish the two branches. Tracing it out removes the cross term.
Even complete knowledge of every two-body density matrix leaves the sign of
the instantaneous spin-up population change undetermined.

## What an edge means

Keep the spin at the center and the axial normal modes in fixed frequency
order. Move a cursor along $\langle\sigma_z(t)\rangle$ to select a
snapshot and pin a second time for comparison. Draw spokes for spin–mode pairs and outer arcs for mode–mode pairs.
Use one width scale in bits throughout the evolution. For either pair
$X,Y$ use the quantum mutual information

$$
I(X:Y)=S(\rho_X)+S(\rho_Y)-S(\rho_{XY}),\qquad
S(\rho)=-\mathrm{Tr}(\rho\log_2\rho).
$$

Take the partial traces of the **normalized, thermally mixed state** at
each time before evaluating entropies. Averaging the information of
individual pure trajectories answers a different question. A product
preparation starts with no edges, even when the couplings are strong.

These weights include classical and quantum correlations. A mode–mode
arc alone establishes neither direct coupling nor entanglement. Show
$I(S:\text{all modes})$ separately, where $S$ denotes the spin.
Adding the spokes can count shared information twice or miss information
present only jointly. Keep $\eta_j$ as fixed mode annotations if needed.

## Connection to the 2016 participation number

For a fixed Hamiltonian and preparation, [Eq. (5)](https://arxiv.org/pdf/1509.07712#page=2)
assigns a **constant** to the whole run,

$$
D_{\mathrm{eff}}=\sum_\alpha w_\alpha
\left(\sum_\beta |\langle\psi_\beta|\phi_\alpha\rangle|^4\right)^{-1}.
$$

The inner sum runs over coupled energy eigenstates. The outer average
uses the initial mixture. Even one oscillator can involve many eigenstates.
There is no unique allocation of this number to modes. The existing
[a2 experiment](../experiments/a2_participation.py) instead follows
spin–Fock populations and the singular values of a trajectory.

For a mode count, let $w_j(t)=I(S:j)$ and $W(t)=\sum_j w_j(t)$.
With resolved nonzero weights, display

$$
N_{\mathrm{corr}}(t)=\frac{W(t)^2}{\sum_j w_j(t)^2}.
$$

This is the reciprocal of the spin node's disparity in
[Valdez et al. (2017), Eq. (3)](https://arxiv.org/pdf/1508.07041#page=2).
We use full mutual information in bits for every pair. The count measures
how evenly the spokes share the weight. Two faint equal spokes and two
strong equal spokes give the same count. Show $W$ beside it and leave
the count undefined when the signal vanishes or is unresolved.
One active spoke always gives one, whatever the Fock-space complexity.

## Which transitions change the spin population?

A separate signed indicator can distinguish the phases that the graphs
in B and C hide. In the fixed spin–Fock basis take $x=({\uparrow},\mathbf n)$ and
$y=({\downarrow},\mathbf m)$. For unitary dynamics with $H$ in energy units,
the [probability current of Schumacher et al., Eq. (7)](https://arxiv.org/pdf/1607.01331#page=2)
gives

$$
J_{x\leftarrow y}(t)=\frac{2}{\hbar}\,\mathrm{Im}\!\left[H_{xy}\rho_{yx}(t)\right],
\qquad \dot P_{\uparrow}(t)=\sum_{\mathbf n,\mathbf m}J_{x\leftarrow y}(t).
$$

Group the terms by the set of modes whose occupations differ between
$\mathbf n$ and $\mathbf m$. Keep the carrier (empty set), single modes
and joint changes separate. Eq. (2) permits several modes to change
in a single flip. Count that process once, with a shared marker for the
participating modes. A positive sign means the transition increases the spin-up population. Opposing
currents can cancel even when each is appreciable.

## First comparison to discuss

Start with two modes at zero detuning. Mark a rising and a falling
crossing of the same non-extremal spin signal around a revival. Compare
the two graphs and the joint spin–environment information on identical
scales. The slope differs by construction. **Does the distribution of
correlations differ too?** Identical graphs would also be informative.

Before any run, choose the parameter set and document the spin convention,
thermal normalization, displacement and Fock cutoff. The [pinned solver](../numerics/clos_ed.py)
returns the spin trace and retained weight. A future study needs the
reduced states and joint coherences as well. Check a decoupled spectator,
the product start, cutoff convergence and the sum of currents against
the derivative of $P_\uparrow=(1+\langle\sigma_z\rangle)/2$. The pinned
Hamiltonian uses ordinary frequency units. Convert to angular frequency
before using it in place of $H/\hbar$.

This proposal extends the [network brainstorm](brainstorm-1218.md) and
the participation question in issue #1. OpenAI Codex drafted the note and
schematic for discussion. No simulation or numerical analysis was performed.
