# Virtual excitation and breakup of the clusters

At the crystal matching energies of about 36–49 eV, a pair of deuterons cannot break up into a deuteron, proton and neutron. That process requires at least the deuteron binding energy, about 2.224 MeV in the [compact calculation](../results/resolved/intrinsic/compact.csv). Complete breakup into four free nucleons costs twice as much. However, the wavefunction during a collision can have components in these configurations. Their coupling back to the open channels can change both fusion rates.

The [closed-channel builder](../src/cf/continuum.py) represents internal excitation with **pseudostates**. These are discrete eigenvectors of the intrinsic Hamiltonian in a finite, square-integrable basis. Each describes a distribution of unbound cluster configurations. Its eigenvalue depends on the basis. It does not identify a measured excited level. [Aoyama et al., section 5.1](https://arxiv.org/pdf/1106.3391#page=15) discuss pseudostates for four-nucleon scattering, including two-nucleon spin and charge sectors beyond those resolved here.

## Construction

For each deuteron $d$, triton $t$ and helion $h$ we solve $H C=N C E$ in the [same S and D wave basis](intrinsic.md) as the corresponding ground state. We use the same interaction and the same $10^{-11}$ relative metric cutoff in each angular block. Writing $X$ for the metric orthogonalizer, we check $C^T N C$ against the identity and the column norms of $X^T(HC-NCE)$. We verify the ground-state energy and overlap, then use the supplied ground vector as column zero to keep the original phase. The remaining columns are ordered by increasing energy independently in each cluster.

An index of zero below denotes a bound cluster. Every extra column has at least one excitation. The energies are relative to two incident deuterons, and $S$ and $\ell$ refer to the spin of the cluster pair and its relative orbital angular momentum.

| Partition | Excitations | $(S,\ell)$ for $J=0$ | $(S,\ell)$ for $J=2$ | Relative threshold |
| --- | --- | --- | --- | --- |
| $d_0+d_j$ | $j>0$ | $(0,0)$ | $(2,0)$ | $E^d_j-E^d_0$ |
| $d_i+d_j$ | $0<i\le j$ | $(0,0)$ | $(2,0)$ | $E^d_i+E^d_j-2E^d_0$ |
| $p+t_j$ | $j>0$ | $(0,0)$ | $(0,2),(1,2)$ | $E^t_j-2E^d_0$ |
| $n+h_j$ | $j>0$ | $(0,0)$ | $(0,2),(1,2)$ | $E^h_j-2E^d_0$ |

Each product uses square-integrable relative Gaussians $r^\ell\exp(-w r^2/2)$ with precision $w$ in fm⁻². These columns belong to the internal solution. They have no independent incident wave, outgoing flux or energy credit. Their couplings to the open products and to each other use the antisymmetrized [four-nucleon kernels](spinors.md). The builder rejects any added threshold at or below 1 keV. The archived boundary responses cover 0–100 eV. The range of the internal Gaussians must be small enough for negligible tails at the matching surface.

For the [primary calculation](expanded.md), the first deuteron pseudostate lies at 0.62741 MeV above the free pair. Its threshold with a ground-state deuteron is 2.85161 MeV above the incoming pair, compared with 2.22420 MeV for the modeled onset of breakup.

For five deuteron scales and a $3\times3$ trimer grid, the three first excited eigenvalues are 1.85837, 4.21529 and 4.63513 MeV relative to the free constituents of $d,t,h$ respectively. The lowest added threshold is 4.08237 MeV above $d+d$, higher than the continuum onset of 2.22400 MeV. This gap illustrates the finite resolution near threshold. Even retaining every eigenvector in one such basis leaves uncertainty in the continuum. The calculation has no explicit negative-parity cluster excitations, spin-singlet pair continuum or separate $pp+nn$ partition.

## Exchange symmetry and normalization

Exchanging two deuteron clusters gives the same antisymmetrized state for the even channel spins and relative S waves used here. For coefficient vectors $x,y$ of orthonormal intrinsic states $i,j$, the normalized symmetric product is

$$
P=\frac{x y^T+y x^T}{\sqrt{2(1+\delta_{ij})}}.
$$

The [primitive ordering](../src/cf/spinors.py) keeps only the upper triangle of the deuteron primitive pairs. Each diagonal coefficient is $\sqrt{3}P_{aa}$ and each off-diagonal coefficient is $\sqrt{3}(P_{ab}+P_{ba})$. This recovers the original factor $\sqrt{3}$ on equal-state products and the factor $\sqrt{6}$ on a distinct ordered product after antisymmetrization. Trimer coefficients retain the factor 2. The [tests](../tests/test_continuum.py) check both spin sectors against the separated-cluster limit for the norm and Hamiltonian, including all cross terms among the first two excitation tiers.

## Selecting the basis

With $m_d$ deuteron excitations and $m_t$ excitations of each trimer, each relative width adds

$$
m_d(m_d+3)/2+(2+J)m_t
$$

products before testing linear dependencies. A common integer count gives nested prefixes in excitation tier $j$. A pair of counts allows separate scans. Decreasing only one of the counts selects a subset that need not be a prefix. The $5,3$ intrinsic basis has 9 deuteron excitations and 35 in each trimer, so its full product set adds 124 columns per width for $J=0$ and 194 for $J=2$.

```python
from cf import continuum, spinor_study, spinors

fit, ground = spinors.states(5, 3)
levels = continuum.spectra(fit, ground)
widths = spinor_study.radial_widths()
extra, metadata = continuum.contraction(2, levels, widths, count=3, indices=[1, 4, 7, 9])
assert extra.shape[0] == len(list(spinors.channel_rows(2, ground, widths)))
assert extra.shape[1] == len(metadata) == 84
```

Each row corresponds to one primitive before the scale factor returned by `spinors.elements`. The returned matrix only contains the new columns. Append zero rows for any compact four-body primitives and apply the primitive scales once, as for the original channel products. The metadata identify each partition, both state indices, the excitation tier, spin, orbital angular momentum, width and relative threshold.
