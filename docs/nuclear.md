# Nuclear reaction flux in a vibrating crystal

The [subsequent tensor calculation](tensor_replay.md) adds the spin-quintet contribution to the singlet results described here.

We use the [microscopic four-nucleon solution](four_body.md) as a boundary condition for the [periodic D–D potential](inner_dft.md) in each crystal. The primary observable is the current entering the triton–proton and helion–neutron channels. The previous contact coefficient appears in a control. The [results](../results/nuclear/README.md) refer to the vibrational drive of a bound pair. The [2025 experiment](beam.md) accelerated ions into a target.

## What changes from crystal to crystal

The internal four-nucleon interaction has no crystal label. Each stationary crystal level $j$ has a different eigenenergy $E_j$, exterior potential $V$, turning point, normalization and approach amplitude. Use $R=40$ fm or $0.00040$ Å in the main calculation. Write $V(r)=C/r+W(r)$ with the point repulsion explicit. We take the finite crystal contribution as constant at $W(R)$ throughout the nuclear region. The local energy used in the scattering calculation is

$$
E_j^{\mathrm{nuc}}=E_j-W(R).
$$

The mutual Coulomb repulsion already appears inside the nuclear calculation. Subtracting all of $V(R)$ would count it twice. The local energy is a matching parameter. It is neither a measured energetic ion component nor an extra source of usable power. Only the energy releases from nuclear binding enter the primary energy budget.

For each energy we evaluate the three-channel boundary matrix and solve with outgoing waves in both product channels. The returned $L_j$ is the radial logarithmic derivative in the incoming channel and $\beta_{jc}$ is its positive loss into product channel $c$. For the outer kinetic operator with physical deuteron mass, continuity of $\kappa u'$ requires scaling both $L$ and $\beta$ by the ratio of the nuclear kinetic coefficient to the exterior one. The ratio is approximately 0.9988. This accounts for the common nucleon mass used by the nuclear Hamiltonian. We keep the original crystal eigenenergies and outer amplitudes. The approximation is appropriate for weak loss without a large resonant shift of the reference level.

## Stationary and driven rates

The [exterior solver](exterior.md) supplies the normalized amplitude $u_j(M_j)$ close to the inner turning point and two real transfer coefficients $P_j,Q_j$. These solve the radial equation between $R$ and $M_j$. With $\gamma$ the unit conversion of $\hbar/\mu$ for a radial density in Å⁻¹ and a derivative in fm⁻¹, set

$$
A_{cj}=\sqrt{\frac{\gamma \beta_{jc}}{9}}\,
\frac{|u_j(M_j)|}{P_j+Q_j L_j}
\frac{b_{jc}}{|b_{jc}|}.
$$

Here $b_{jc}$ is the complex exit amplitude at $R$ for a unit entrance value. The phase convention takes the real reference radial functions positive near their inner turning points. The same reaction surface fixes the observation phase for all levels of one product channel. The stationary rate is $\lambda_{jc}=|A_{cj}|^2$. At equilibrium, populations are Boltzmann weights and each branch rate is the weighted sum over levels.

Each deuteron has spin 1. For independent unpolarized spins on two sites one of the nine spin states is a singlet. We use this prior in the primary result. Conditioning instead on the six symmetric spin states would multiply that result by 1.5. A prepared pure singlet would multiply it by 9, holding the exterior solution fixed. None of these gives the omitted spin-quintet transfer. The [conditional bound](exterior.md#a-conditional-check-independent-of-nuclear-input) makes no singlet penalty.

The [two-pulse evolution](dynamics.md) provides $\rho(t)$ using the same reference Hamiltonian and bath for every nuclear model. We integrate this density matrix with trapezoidal weights in seconds. The expected number of reactions in channel $c$ is

$$
B_c=A_c\left[\int_0^T\rho(t)\,dt\right]A_c^\dagger .
$$

This assumes coherence across vibrational levels within one product channel, which may overstate interference if the final states are distinguishable. The diagonal comparison discards off-diagonal terms at readout while keeping the driven populations. Proton and neutron **counts** add. There is no amplitude interference between the two products. Since the computed loss is tiny, we omit depletion and any reaction feedback. We verify that contracting the integrated density with the earlier rate operator reproduces the original time-integrated count.

The gross gain is $(B_p Q_p+B_n Q_n)/W_+$, where $W_+$ is the sum of positive work delivered during the kicks. For the new calculation the releases come from the same Hamiltonian's cluster binding energies, $Q_p=B_t-2B_d$ and $Q_n=B_h-2B_d$ where $B_t,B_h,B_d$ denote binding energies. The primary values are 3.99435 and 3.25842 MeV. The [chiral benchmark](chiral.md) uses tabulated rest masses from SciPy constants, giving approximately 4.033 and 3.269 MeV. The historical comparison uses the original 3.65 MeV average.

## Archive and reproduction

Use the [repository installation](../README.md#run-it). The following command reads the saved electronic energies and nuclear pole expansions, solves for the outgoing channels at each local energy, propagates the crystal dynamics and renders the figure.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf nuclear --out run/nuclear --jobs 2 --verify --refine --plot
```

To rebuild the four-nucleon matrices first, see [the nuclear solver instructions](four_body.md#reproduction). The [electronic archive](inner_dft.md#reproduction) can be rebuilt separately. The same `--source` and `--outer` options select the two electronic archives as in the [earlier replay](inner_replay.md). The archived nuclear kernels contain no species-specific drive settings.

- [scattering](../results/nuclear/scattering) stores the pole energies, three surface residues per pole, matching radius, norm and projection diagnostics and channel energy releases for each nuclear calculation.
- [levels.csv](../results/nuclear/levels.csv) gives the per-level energies, matched losses and phases, logarithms of both transfer coefficients and the normalized amplitude. Columns starting with `ln_` use natural logarithms. The total imaginary logarithmic derivative is minus the sum of the two loss columns. The two `log10_*_s` rates include the spin weight.
- [thermal.csv](../results/nuclear/thermal.csv) gives rates at 100 and 300 K. [driven.csv](../results/nuclear/driven.csv) gives integrated counts, drive work, gain and benchmark ratios for each pulse phase. The `log10_bound` column allows arbitrary normalized states in the retained space and passive surfaces with a nonnegative real logarithmic derivative. It credits 4.1 MeV per reaction. The proof and qualifications are [here](exterior.md).
- [leaders.csv](../results/nuclear/leaders.csv) first selects the finest available **outer electronic** mesh at each strain and bond, then takes the largest direct singlet gain for each crystal. Each row evaluates all comparisons at that setting.
- [variations.csv](../results/nuclear/variations.csv) applies each alternative nuclear solution to the same direct crystal trajectories. It includes the primary solution for comparison. The [refinement table](../results/nuclear/refinement.csv) repeats selected direct runs with 64 vibrational levels, half the spatial step and four times the nominal time resolution. The [summary](../results/nuclear/summary.json) reports the largest changes.
