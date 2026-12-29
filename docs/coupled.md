# Repeated tensor interactions in the four-nucleon problem

The [later calculation](spinors.md) retains the internal S and D waves in the collision and studies rate stability as the basis grows. This page describes the earlier projected model.

## What the two runs answer

The [earlier calculation](tensor.md) sent the central incoming wave through the tensor force once. A first-order amplitude can miss large changes to the incoming wave and the phase of the outgoing waves. Here the incident and product waves are unknowns of the **same linear system**. Repeated transfers, including returns to the entrance, are summed by taking a matrix inverse. No expansion in the tensor strength, small loss assumption inside the nuclear calculation or fitted D–D cross section is used.

We distinguish two experiments with the simulator.

1. [Fixed channels](../src/cf/fixed_iteration.py) isolates iteration. Keep the original central states, calibrated transition matrix and singlet. Put the transition and its Hermitian conjugate into the spin-two Hamiltonian. Solve exactly within that space. The original interaction had been calibrated at first order. Iterating it without a refit is a diagnostic.
2. [Refitted channels](../src/cf/coupled.py) uses a nonperturbative two-body fit, re-solves the three-body states and includes tensor coupling between D waves and back into the singlet sector. It restores the calculated coupled cluster thresholds within a projected channel model and checks the effect of a further fit to the helium-4 binding energy. This is the reference for the [new crystal study](../results/coupled/README.md).

Both runs use effective nuclear forces and finite channel spaces. The reference results depend strongly on those choices. The free-space checks in the report show substantial quantitative disagreement with a more complete nuclear calculation. The simulator cannot supply a precise first-principles absolute fusion rate.

## Binding and force parameters

The [coupled deuteron calculation](coupled_nn.md) solves for the scalar and tensor strengths simultaneously, including the $-2V_T$ term within the deuteron D wave. The binding and asymptotic D/S ratio are inputs. The spin-singlet two-nucleon force, repulsive proton Coulomb term and three-nucleon regulator retain their [previous form](four_body.md#hamiltonian). The three-nucleon strength is refitted. The experimental few-body targets are rounded as in [Schiavilla et al., Table X](https://arxiv.org/pdf/2102.02327#page=10). We use 8.48 MeV for the triton and 28.30 MeV for helium-4. The helion binding of about 7.72 MeV is a check.

For the three-body bound states the [cluster calculation](../src/cf/coupled_clusters.py) couples orbital angular momentum 0 and spin 1/2 to orbital angular momentum 2 and spin 3/2 at total angular momentum 1/2. Each width pair has both scalar spin couplings and three possible directions for the D-wave solid harmonic, $x_1,x_2,x_1+x_2$. All three nucleons are antisymmetrized. An auxiliary spin-half spectator permits recoupling through the four-body angular library at $J=0$. Only permutations of the active three particles and operators on them survive. The auxiliary Gaussian is a unit-normalized spectator with width parameter 0.5 fm⁻². Its constant kinetic energy is subtracted. The tensor coupling of the two charge states is identical. Proton Coulomb repulsion differentiates their energies.

Diagonalizing in the positive norm subspace gives the triton ground energy as a function of the three-nucleon strength. A scalar root search fixes that strength to the target binding. The same interaction then gives the helion state. The code removes metric eigenvalues below $10^{-11}$ of the largest within each triple sector. The [three-body tests](../tests/test_coupled_basis.py) reconstruct the D wave from the S wave and its exact energy-dependent Schur complement, and independently test the recoupling without an inert spectator.

## Retained four-nucleon space

For each row there are radial channel functions and compact four-body distortions. The two spin sectors each have one incident D–D S wave. The table lists the outgoing or distortion channels in their archived order.

| $J^\pi$ | Entrance | Other channel blocks |
| --- | --- | --- |
| $0^+$ | $^1S_0$ D–D | $^1S_0$ proton–triton and neutron–helion, $^5D_0$ D–D |
| $2^+$ | $^5S_2$ D–D | $^1D_2$ D–D, proton–triton and neutron–helion, $^3D_2$ proton–triton and neutron–helion, $^5D_2$ D–D |

The added quintet D–D states are important because eliminating them from a single-insertion transition cannot justify eliminating them from repeated scattering. They can transfer back into other waves. The fixed-channel comparison omits the last D–D state of each row and every D-to-D tensor element, as in the old transition model. A spin-one D–D D wave is forbidden by exchange symmetry.

The [matrix builder](../src/cf/coupled_basis.py) includes all 24 fermion permutations, center-of-mass-free Jacobi coordinates, and the [central and S-to-D kernels](tensor.md#spatial-matrix-elements). It evaluates the S-to-D entries using a trace over magnetic projections with the pair along the quantization axis. The [D-to-D tensor integral](tensor_dd.md) acts within a D wave as well as between different total spins. Tensor matrix elements with $S+S'<2$ vanish. In particular there is no direct tensor interaction from a spin-zero to a spin-one D wave. The reverse of each transition is its transpose.

### Projection of the asymptotic clusters

The fitted deuteron, triton and helion contain internal D waves. Products of internal and external D waves would require higher-degree spatial polynomials and additional angular couplings. The present four-body channel basis uses their **unit-normalized scalar projections** in the separated products. It retains D-wave motion of the relative coordinate and D-wave distortions in all three Jacobi vectors. This truncation changes the intrinsic energy. Using a full bound-state threshold directly to subtract the pure scalar matrix element would leave a nonvanishing constant interaction at infinite separation.

Let $\epsilon_c^S$ be the calculated expectation of the central intrinsic Hamiltonian in the normalized scalar projection, and $\epsilon_c$ the coupled cluster threshold. The D–D values include both deuterons. The [scattering assembler](../src/cf/coupled.py) first subtracts the scalar direct kernels with $\epsilon_c^S$ and restores those same direct operators on the Galerkin interval. Relative motion is represented by the [regular radial functions](tensor.md#outgoing-boundary-problem) with free surface amplitudes. Each free radial norm is transformed to the identity. The full projected norm $N$ still includes exchange and nonorthogonal compact states.

We use an explicit **threshold matching approximation**. Let $C$ denote all separated channel functions of a given orbital and spin sector and $:$ all functions, including compact ones. Define

$$
 P=N_{CC}^{-1/2}N_{C,:},\qquad
 H_{\rm matched}=H+P^T\operatorname{diag}(\epsilon_c-\epsilon_c^S)P.
$$

This correction is Hermitian. It restores the coupled internal energies for separated channels and vanishes on compact states orthogonal to the whole channel space. Symmetric orthogonalization is used for reaction channels in, for example, [Baroni et al., Sec. II](https://arxiv.org/pdf/1301.3450#page=5). The particular compression and binding correction above are modeling choices in this repository. There is no claim of equivalence to a calculation with the full internal D states. The `projectors` variation constructs a projector for each partition independently. Their overlap at small separation changes the short-range correction. The [table](../results/coupled/scattering/convergence.csv) includes the scalar and coupled intrinsic energies to show how large a correction is being made.

### Check on the helium-4 pole

With only the refitted two- and three-body forces the model binds helium-4 too strongly. The `no_four` calculation retains that result. To check how strongly this defect drives the reaction, the reference model includes a phenomenological, spin-independent **real four-body force** fitted only to a bound energy,

$$
 V_4=C_4 B,\qquad B=\exp(-\rho^2/R_4^2),\qquad
 \rho^2=\sum_{i=1}^4|\mathbf r_i-\mathbf R_{\rm cm}|^2.
$$

In orthogonal Jacobi coordinates the same $\rho^2$ is the sum of squared coordinates. For each Gaussian overlap replace the matrix $A+B_{\rm ket}$ by $A+B_{\rm ket}+2I/R_4^2$ and retain the original normalizations. We choose a short range $R_4=2.0$ fm and test 2.6 fm separately. No reaction loss is added to this potential. The alpha energy cannot determine its range or spin dependence. These assumptions, particularly applying the same term in the $J=2$ sector, are an important source of uncertainty.

Set $E_*=-28.30\,\mathrm{MeV}-\epsilon_{dd}$. For a trial $q$ such that $H_{J=0}+qB-E_*I$ is positive definite, solve

$$
 B v=\lambda(H_{J=0}+qB-E_*I)v,\qquad C_4=q-1/\lambda_{\max}.
$$

At this strength the shifted Hamiltonian is positive semidefinite with its lowest eigenvalue zero. Each variation with this term refits the strength and verifies the pole. The same real potential then enters the quintet sector. The resulting calculation is a sensitivity study of the projected Hamiltonian. It lacks an order-complete effective field theory.

## All-orders solution and checks

Measure energies relative to $\epsilon_{dd}$. After removing near-null norm modes, the retained Hamiltonian is a real symmetric block matrix,

$$
 H_J=\begin{pmatrix}H_S & V_{SD} \\ V_{DS}& H_D+V_{DD}\end{pmatrix},\qquad
 G(E)=U\,\operatorname{diag}[(E_\nu-E)^{-1}]\,U^T.
$$

$U$ contains channel surface values of the eigenvectors of **the entire coupled matrix**. The matrix inverse includes arbitrarily many returns to the incident channel. Eliminating the D sector yields the full energy-dependent term $-V_{SD}(H_D+V_{DD}-E)^{-1}V_{DS}$ in the S-sector operator, with the appropriate boundary terms for open channels. We retain both the real and imaginary response. Adding a separate first-order loss would count transfers twice.

Set $D=G^{-1}$. Index 0 denotes the incident channel with unit surface value. With $B_x=\operatorname{diag}(\kappa_c L_c^{(+)})$ for all other channels, solve

$$
 b=-(D_{xx}-B_x)^{-1}D_{x0},\qquad
 L=(D_{00}+D_{0x}b)/\kappa_{dd},\qquad
 \beta_c=\frac{\kappa_c}{\kappa_{dd}}\operatorname{Im}L_c^{(+)}|b_c|^2 .
$$

The elastic D–D D waves use the real outgoing derivative, neglecting the exponentially small probability of transmission back through their barrier in the crystal energy interval. Only outgoing proton and neutron branches contribute to the fusion count. Current conservation requires $\sum_c\beta_c=-\operatorname{Im}L$. The [tests](../tests/test_coupled.py) compare the surface method to solving the complex internal linear system directly, check reciprocity and unitarity in the transmitting channels, and recover the Born result when the original coupling is scaled down. The full pole matrices are saved, so each local crystal energy receives a new solution without interpolation. The weak-loss approximation enters only in holding the exterior trajectory fixed for the [energy calculation](coupled_replay.md).

The [numerical scan](../src/cf/coupled_study.py) changes the basis, random seed for the scrambled Sobol sequence, projection, matching radius, force range and input constraints. The `sd_only` diagnostic retains S–D iteration and disables the D–D tensor matrix, where D refers to orbital angular momentum. The `triplet` and `refit` variants also constrain the triplet scattering length in the two-body fit. No variant uses a D–D fusion datum to choose its parameters. Only the specific choices in the scan are tested.

## Reproduction

Use the [installed checkout](../README.md#run-it) and a C++17 compiler to rebuild the microscopic matrices. The first command below sets numerical library thread limits. The tensor kernels distribute Gaussian integrals over the requested workers. The larger models require several GB of memory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.coupled_study --out run/coupled/scattering --jobs 4
python -m cf.fixed_iteration --out run/coupled/fixed/scattering --jobs 4
cf coupled --scattering run/coupled/scattering --out run/coupled --verify --refine --jobs 4
cf coupled --scattering run/coupled/fixed/scattering --out run/coupled/fixed --verify --refine --jobs 4
python -m cf.window_bound --source run/coupled --out run/coupled --jobs 4
python -m cf.coupled_compare --source run/coupled --earlier results/tensor --out run/coupled
python -m pytest -q tests/test_coupled*.py tests/test_tensor_dd.py
```

The fixed comparison uses the previous [archived singlet](../results/nuclear/scattering/primary.npz) by default. The two `cf coupled` commands can also replay the published nuclear archives without compiling any code. Replace `run/coupled` with `results/coupled` in their `--scattering` arguments only.
