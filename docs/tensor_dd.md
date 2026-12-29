# The tensor force between two D waves

The [matrix routine](../src/cf/tensor_dd.py) evaluates the same two-nucleon operator as the [S-to-D transition](tensor.md#nuclear-input), with orbital angular momentum $L=2$ on **both** sides. Here D labels an orbital wave. The cluster channels can include two deuterons, a proton and triton, or a neutron and helion. These matrix elements are needed when the interaction also acts within the D-wave subspace.

The call `matrix(bra, ket, cutoffs, jobs, J=2)` accepts two [primitive bases](../src/cf/tensor_basis.py) and a vector of cutoffs in fm⁻¹. It returns an array in fm² indexed by cutoff, bra primitive and ket primitive. It includes the full antisymmetrizer. The caller applies the basis contractions and multiplies each cutoff slice by its own $C_T$ in MeV/fm². The result is a Hamiltonian block in MeV. A matrix element by itself gives neither a rate nor an outgoing flux.

| Total angular momentum | Allowed D states | Nonzero tensor blocks up to transposition |
| --- | --- | --- |
| $J=2$ | $^1D_2$, $^3D_2$, $^5D_2$ | $1$–$5$, $3$–$3$, $3$–$5$, $5$–$5$ |
| $J=0$ | $^5D_0$ | $5$–$5$ |

The numbers in the last column are spin multiplicities $2S+1$. A rank-two spin operator requires $S_b + S_k \geq 2$. The other blocks at $J=2$ vanish before any spatial integration.

## Angular reduction

Let $\chi_{SM}$ denote a four-spin state and $\tau$ its isospin partner. Use the Condon–Shortley convention with orbital angular momentum coupled first. For a fixed pair $i,j$ and permutation $P$ of the ket, the angular matrix is independent of the total magnetic projection. Average over that projection first. Rotational invariance then permits evaluating the angular integrand along $\hat z$. Only $Y_{20}$ remains, with $4\pi|Y_{20}(\hat z)|^2=5$. The angular and exchange weight is

$$
 W_{P,ij} = \frac{\operatorname{sgn}P}{24}
 \left\langle\tau_b\left|\frac{1-P^\tau_{ij}}{2}\right|P\tau_k\right\rangle
 \frac{5}{2J+1}
 \sum_{M=-J}^{J}
 c_{S_b M}c_{S_k M}
 \langle\chi_{S_b M}|3\sigma_{iz}\sigma_{jz}-2P^\sigma_{ij}+1|P\chi_{S_k M}\rangle ,
$$

where $c_{SM}=\langle 2\,0,S\,M|J\,M\rangle$. The spin operator follows from $\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j=2P^\sigma_{ij}-1$. The terms at opposite $M$ agree. These are the nonnegative-$M$ coefficients used by the routine.

| $J$ | $S$ | $M=0$ | $M=1$ | $M=2$ |
| --- | --- | --- | --- | --- |
| 2 | 0 | $1$ | | |
| 2 | 1 | $0$ | $-1/\sqrt{2}$ | |
| 2 | 2 | $-2/\sqrt{14}$ | $-1/\sqrt{14}$ | $2/\sqrt{14}$ |
| 0 | 2 | $1/\sqrt{5}$ | | |

For a quintet on both sides the spin and angular factors alone are $3/7$ for $J=2$ and $-2$ for $J=0$. With the same spatial and isospin basis this gives a matrix ratio of $-14/3$.

## Gaussian contractions

The [native kernel](../src/cf/tensor_dd.cpp) uses the normalized Gaussian and D-wave definitions from the [spatial calculation](tensor.md#spatial-matrix-elements). Both D waves carry the variance divisor, even if a spin-two basis was originally built for an S wave. The routine computes these factors locally so the same input can be reused.

For a permutation of the ket, take its transformed matrix $B$ and transformed axis $v$. Let $u$ be the bra axis and $d$ the Jacobi vector for the pair. Set

$$
 C=(A+B)^{-1},\qquad z=u^TCv,\quad f=u^TCd,\quad g=v^TCd,\quad q=d^TCd,
 \qquad \ell=\Lambda^2/2,\quad t=1+\ell q .
$$

The regulator $\exp(-\ell r_{ij}^2/2)$ multiplies the scalar overlap $\mathcal N_P$ by $t^{-3/2}$ and changes the three cross covariances to $z-\ell fg/t$, $f/t$ and $g/t$. Each of the two solid harmonics and the pair tensor is a traceless quadratic. A Gaussian contraction within any one of them takes its trace and vanishes. Every surviving term therefore has one contraction between each pair of quadratics. The spatial dependence is proportional to the product of those three updated cross covariances.

To fix the coefficient, take all three vectors equal. A three-dimensional Gaussian of Cartesian variance $s$ has $\langle r^6\rangle=105s^3$. Dividing by $\sqrt{15}$ from each normalized D harmonic gives the factor seven. The complete matrix per unit tensor strength is

$$
 \sum_{P}\sum_{i<j}
 W_{P,ij}\,\mathcal N_P\,
 \frac{7fg}{s_A s_B\, t^{7/2}}
 \left(z-\frac{\ell fg}{t}\right).
$$

If the same basis object appears on both sides, the native routine evaluates one triangle and reflects it. Distinct basis objects use the full rectangular calculation.

## Independent checks

Run `python -m pytest -q tests/test_tensor_dd.py` with a C++17 compiler available. The [tests](../tests/test_tensor_dd.py) integrate the directional tensor on a sphere at fixed $M=J$, including magnetic components absent along the polar axis. They also integrate the degree-six Gaussian moment numerically by Gauss–Hermite quadrature under the full regulated covariance. Other checks cover permutation signs, reciprocity, forbidden blocks, single and multiple cutoffs, and reuse of a quintet basis without mutation.

These checks establish the matrix normalization and algebra. They do not establish convergence of a particular scattering basis or calibrate the interaction when it is iterated.
