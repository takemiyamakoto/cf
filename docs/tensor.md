# Calculating the tensor-driven D–D transition

This page describes the first-order baseline. The [coupled calculation](coupled.md) includes repeated interactions and compares both models at [identical crystal settings](../results/coupled/README.md).

## What is calculated

The incoming deuterons have spin one. In a relative S wave they can be in a symmetric spin quintet with $S=2$, giving $J^\pi=2^+$. A proton and a triton each have spin one-half, so their combined spin is at most one. The same holds for a neutron and a helion. A central interaction conserves orbital and spin angular momentum separately, which prevents this transfer from the quintet. A rank-two tensor interaction can move two units of angular momentum into relative motion while conserving total angular momentum and parity. The product waves are then $^1D_2$ and $^3D_2$.

This calculation constructs those amplitudes directly from a low-energy nucleon Hamiltonian. It uses **no D–D fusion probabilities, cross sections or astrophysical S factors as inputs**. It is a microscopic, first-order distorted-wave calculation. The Hamiltonian contains empirical low-energy constants, and this truncation has no controlled error estimate. It does not derive the force from quarks and gluons. For context, [Arai et al., Fig. 4](https://doi.org/10.1088/1742-6596/436/1/012024) separate the two tensor transitions in a calculation with a realistic nuclear interaction. We use that work for comparison only.

The nuclear force is common to all crystals. Each level in each crystal supplies its own local energy and incident wave. The [matching and drive calculation](tensor_replay.md) uses both this channel and the [earlier singlet](four_body.md). The [results](../results/tensor/README.md) also give the changes under variations of the nuclear calculation.

## Nuclear input

We retain the [central two- and three-body forces and Coulomb term](four_body.md#hamiltonian) from [Avraham and Bazak, Table I](https://arxiv.org/pdf/2509.11180#page=2). To that background add one insertion of

$$
 V_T=C_T\sum_{i<j} r_{ij}^2 e^{-(\Lambda_T r_{ij}/2)^2} P^{ij}_{T=0}
 [3(\boldsymbol\sigma_i\cdot\hat r_{ij})(\boldsymbol\sigma_j\cdot\hat r_{ij})
 -\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j].
$$

The isospin projector is $(1-P^\tau_{ij})/2$. For a Gaussian $C(r)$, the tensor derivative $C''-C'/r$ is proportional to $r^2 C(r)$. This motivates the shape, with all constant factors absorbed into $C_T$. See [Schiavilla et al., Eqs. (2.7), (A14–15)](https://arxiv.org/pdf/2102.02327). Only the isosinglet tensor coefficient is constrained here. This choice does not include the complete set of operators at any higher order in pionless effective field theory.

### Determining the strength without fusion data

The deuteron is mostly an S wave with a small D wave. We fix $C_T$ with the measured ratio of asymptotic amplitudes $\eta=0.0256\pm0.0004$ from [Rodning and Knutson](https://doi.org/10.1103/PhysRevC.41.898), tabulated in [Schiavilla et al., Table V](https://arxiv.org/pdf/2102.02327#page=7). The use of the asymptotic ratio to fix the mixing operator follows [Phillips, Rupak and Savage](https://arxiv.org/pdf/nucl-th/9908054#page=6). They use a slightly different value inferred from scattering.

With $K=\hbar^2/m_N=41.47$ MeV fm², central triplet potential $V_t$ and $B=K\kappa^2$, the [two-body solver](../src/cf/tensor_nn.py) solves

$$
 \begin{aligned}
 [-K\partial_r^2+V_t+B]u &=0,\\
 [-K\partial_r^2+6K/r^2+V_t+B]w
 &=-\sqrt8\,C_T r^2 e^{-(\Lambda_T r/2)^2}u .
 \end{aligned}
$$

The regular variables are $u/r$ and $w/r^3$. At the outer edge, $u=A_S e^{-x}$ and $w=\eta A_S e^{-x}(1+3/x+3/x^2)$ with $x=\kappa r$. The solution for unit strength fixes the linear response and hence $C_T$. The primary cutoff $1.29624$ fm⁻¹ is the triplet cutoff. Changing the cutoff to 1.0 or 1.6 fm⁻¹ requires a fresh calibration at fixed $\eta$. The two measurement endpoints are separate variations.

At the primary cutoff we find $C_T=-13.0110$ MeV/fm², $B=2.21364$ MeV and $A_S=0.87749$ fm$^{-1/2}$. For unit S-wave norm the squared D response integrates to 0.04868. A separate [finite-difference calculation](../tests/test_tensor_nn.py) checks these quantities. The unrenormalized second-order energy correction $\langle u|V_{SD}|w\rangle$ is **−3.32 MeV**. This exceeds the central binding energy in magnitude. Iterating this tensor interaction together with an unchanged central force would spoil the fitted binding scale. The diagnostic warns that missing terms may be important even though the leading reaction amplitude is well defined.

## Four-nucleon wavefunctions

Use the same mass-scaled Jacobi coordinates, normalized Gaussians and full antisymmetrizer as for the [central calculation](four_body.md#matrix-construction). The [basis generator](../src/cf/tensor_basis.py) constructs three separate central problems.

| Total spin | Orbital angular momentum | Surface channels |
| --- | --- | --- |
| 2 | 0 | $d+d$ |
| 0 | 2 | $d+d$, $p+t$, $n+{}^3\mathrm{He}$ |
| 1 | 2 | $p+t$, $n+{}^3\mathrm{He}$ |

The spin-zero D–D D wave participates in the final-state distortion. Its elastic flux is excluded from the fusion yield. The spin-one D–D channel with even orbital angular momentum is forbidden by exchange symmetry. A spin-two outgoing D wave cannot yield either pair of spin-one-half clusters through the remaining central interactions. It has no contribution to the first-order transfer. A path that requires two tensor insertions is outside this approximation.

The primary calculation uses the same ten deuteron widths, $6\times6$ three-body grid with both spin couplings, and 22 radial widths as the central calculation. Each sector includes 850 compact correlated Gaussians with the six independent pair correlations. The D sectors use an additional global vector. For cluster terms it points along the relative Jacobi coordinate. Compact vectors come from a second scrambled Sobol sequence in $[-1,1]^3$ with seed offset 97. The overall scale cancels. The [sensitivity table](../results/tensor/scattering/convergence.csv) records the basis, norm cuts and effective ranks.

### Spatial matrix elements

A normalized scalar Gaussian $G_A$ becomes a D function by multiplication by

$$
 \frac{\sqrt{4\pi}\,|y|^2Y_{2m}(\hat y)}{\sqrt{15}\,s_A},
 \qquad y=u^Tx,\qquad s_A=u^TA^{-1}u/2 .
$$

Under a permutation with Jacobi matrix $T$, the ket matrix and vector become $T^TBT$ and $T^Tv$. In what follows $B,v$ already include that transformation. Write $C=(A+B)^{-1}$, $z=u^TCv$, and $\mathcal N$ for the scalar overlap. The D overlap and kinetic energy are $\mathcal N/(s_As_B)$ times

$$
 z^2,\qquad \frac{\hbar^2}{2m_N}
 \left[3\operatorname{Tr}(ACB) z^2+4z u^TCBACv\right].
$$

For a regulator $\exp[-\ell|d^Tx|^2/2]$ let $q=d^TCd$, $f=u^TCd$, $g=d^TCv$. Multiply the scalar overlap by $(1+\ell q)^{-3/2}$ and replace $z$ by $z-\ell fg/(1+\ell q)$. For a pair of regulators on a triple apply the same rank-two covariance update with the two edge vectors and the corresponding determinant. The orientation of each edge matters in the off-diagonal term. For $1/|d^Tx|$, replace $z^2$ by

$$
 \sqrt{\frac{2}{\pi q}}\left(z^2-\frac{2zfg}{3q}+\frac{f^2g^2}{5q^2}\right).
$$

### Tensor projection

Choose $J=M=2$, so the incoming four spins are all up. The part of the pair tensor that flips both spins is $3\sin^2\theta\,e^{2i\phi}$. Projecting onto $m_L=2$ gives $\sqrt{24/5}$. Divide by $\langle 2\,2,S\,0|2\,2\rangle$, equal to 1 for spin zero and $\sqrt{2/3}$ for spin one, to recover the coupled matrix element. This works because the interaction commutes with total angular momentum. The [angular check](../tests/test_tensor_basis.py) independently integrates the full coupled expression including $m_L=1,m_S=1$ for spin one.

For each pair and permutation the spatial and angular factor between a D bra and an S ket is

$$
 C_T\mathcal N \frac{\sqrt{72}\,f^2}
 {s_A \langle 2\,2,S\,0|2\,2\rangle(1+\Lambda_T^2 q/2)^{7/2}} .
$$

Multiply by the bra spin overlap with the two flipped spins, the projected isospin overlap with the permuted entrance and the permutation parity divided by 24. The [compiled kernel](../src/cf/tensor.cpp) sums the six pairs. Contract each channel with its normalized cluster eigenvectors.

## Outgoing boundary problem

Subtract the free-channel kernels and restore them in the finite-interval basis as in the [singlet calculation](four_body.md#interior-and-exterior-waves). The [radial module](../src/cf/tensor_radial.py) includes $6/r^2$ in the D-wave kinetic form. The regular reduced D basis is $\sqrt{(2i+7)/R}(r/R)^3P_i^{(0,6)}(2r/R-1)$. All sectors use their own positive metric modes and the same physical radius. The primary radius is 40 fm.

In each sector let $U$ be the surface matrix in the orthonormal internal eigenbasis and $D=\operatorname{diag}[(E_\nu-E)^{-1}]$. For the single S entrance set its radial value at the surface to one. The interior coefficients and real elastic slope are

$$
 c_S=D_SU_S^T/(U_SD_SU_S^T),\qquad
 L_0=1/(\kappa_{dd} U_SD_SU_S^T).
$$

Here $\kappa_c=\hbar^2/(2\mu_c)$. In a D sector define $F=V_{DS}c_S$ and $B=\operatorname{diag}(\kappa_c L_c^{(+)})$. The surface amplitudes $b$ and interior response $c_D$ satisfy

$$
 (I-U_DD_DU_D^TB)b=-U_DD_DF,\qquad
 c_D=D_D(U_D^T B b-F).
$$

This is a first-order tensor source between waves that already contain central scattering and exchange. The proton exit has an outgoing Coulomb boundary and the neutron exit a free outgoing D boundary. For the nearly closed D–D D wave we include the energy-dependent real derivative from the rotated Whittaker integral. We drop the exponentially small transmission back through the D–D barrier. At zero energy the irregular solution is proportional to $\sqrt r K_5(2\sqrt{br})$ with $b=e^2/\kappa_{dd}$.

Each product contributes $\beta_c=(\kappa_c/\kappa_{dd})\operatorname{Im} L_c^{(+)}|b_c|^2$. Check that their sum equals $-\operatorname{Im}\sum_D F^\dagger c_D/\kappa_{dd}$ independently. To match to the [exterior solver](exterior.md), use $L=L_0-i\sum_c\beta_c$. The imaginary part accounts for loss. Retaining it in the matching denominator affects the rate only beyond the calculated order. We record the real second-order feedback as a diagnostic and omit it from the elastic slope. We do not claim a complete iterated or unitary coupled-channel calculation.

The [solver](../src/cf/tensor.py) tabulates real elastic slopes and four complex amplitudes every 10 eV from 0 to 100 eV. It checks the cubic interpolation against fresh calculations at the ten intervening midpoints. It reconstructs each current from the interpolated amplitudes and the outgoing derivative at the requested energy. Extrapolation is disabled. The [beam diagnostic](../src/cf/tensor_benchmark.py) evaluates the nuclear equations again for 1, 100 and 1,000 eV without interpolation, using the Coulomb Wronskian to avoid subtracting nearly equal numbers. Its identical-particle beam normalization differs from the site-pair normalization.

## Reproduction

From a checkout with the [development environment](../README.md#run-it) and a C++17 compiler, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.four_body --out run/nuclear/scattering
python -m cf.tensor --out run/tensor/scattering --jobs 4
python -m cf.tensor_benchmark --singlet run/nuclear/scattering/primary.npz \
  --out run/tensor/scattering/beam.csv --jobs 4
cf tensor --singlet run/nuclear/scattering/primary.npz \
  --scattering run/tensor/scattering --out run/tensor --verify --refine --jobs 4
python -m pytest -q tests/test_tensor*.py
```

The beam diagnostic rebuilds the primary tensor basis. All inputs for the crystal replay alone are in the repository. See [replay options and column definitions](tensor_replay.md). Numerical results depend on the finite basis and projection. The method omits explicit pions, a consistent higher-order force fit, isotriplet tensor terms, tensor corrections to the singlet and the asymptotic cluster states, and higher incident partial waves. The short-range transition rate is consequently an estimate.
