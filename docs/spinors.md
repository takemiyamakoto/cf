# Scattering with both components of each bound cluster

The [later study](expanded.md) adds virtual breakup, changes the radial matching and tests larger bases with mixed-precision solves. This page describes the original bound-cluster calculation.

The earlier [projected calculation](coupled.md) discarded the internal D waves when forming separated clusters. It then shifted the thresholds to compensate for the missing binding. Here the scattering calculation uses the **whole finite S,D eigenvector** in every incident and product channel. Each cluster has the same intrinsic energy inside the channel products as in its isolated solution. No scalar renormalization or threshold shift is required.

A complete four-body Hilbert space is infinite. This calculation resolves a specific omission from the earlier model. A finite basis still limits each bound state and the internal scattering wave, including virtual cluster excitations. It is a microscopic, effective-Hamiltonian calculation. It cannot establish an exact rate from fundamental interactions.

## Force and spaces

The two-body term is the [coupled fit](coupled_nn.md). The three-body term retains the strength −18.684198418375367 MeV fitted in the earlier primary calculation. We hold the interaction fixed, including its regulators, through every increase in basis size. The [isolated cluster study](intrinsic.md) tracks the resulting binding drift. There is **no fitted four-body term** in this series. The old term was introduced to compensate for overbinding in a different projected model. We compute its unit matrix for testing, but set its strength to zero. The helium-4 ground energy is a prediction. No fusion rate or experimental cross section is an input.

For comparison the [nested control](nested.md) retains the earlier scalar projection, its extra channels, threshold correction and a fixed four-body term. Changes between the two families include these differences as well as the cluster wavefunctions. Only a comparison within one fixed-force sequence isolates a basis change.

[The channel builder](../src/cf/spinors.py) forms the products below with orthogonal mass-scaled Jacobi coordinates. The deuteron D component has pair spin 1. The triton and helion D components have spin 3/2 coupled to internal angular momentum 1/2. Orbital angular momentum precedes spin in the Clebsch–Gordan coefficients.

| Total angular momentum and parity | Incident wave | Product waves for each of p + t and n + ³He | Compact orbital and spin blocks $(L,S)$ |
| --- | --- | --- | --- |
| $0^+$ | $^1S_0$ d + d | $^1S_0$ | $(0,0),(2,2)$ |
| $2^+$ | $^5S_2$ d + d | $^1D_2, {}^3D_2$ | $(0,2),(2,0),(2,1),(2,2)$ |

The table gives the **relative** partial waves of the clusters. In each deuteron pair the intrinsic product includes SS, SD, DS and DD. The three-body products include the coupling of an internal D wave to the external D wave of the product channel. These products retain angular dependence through fourth degree. Exchanging identical deuterons in these even-spin entrance waves leaves the antisymmetrized products unchanged. We combine the two equivalent width orderings exactly. The separated-state normalization factors are $\sqrt{3}$ and $2$ under the idempotent four-nucleon antisymmetrizer, as in the [singlet calculation](four_body.md).

One additional approximation matters. The basis includes relative D-wave distortions of the incident pair only as square-integrable configurations, without separate elastic d + d D-wave surfaces. The incident relative S wave and all six product currents have explicit boundary values. Higher incident partial waves, a complete spectrum of internally excited and breakup channels, and some allowed short-range spin and orbital configurations are missing. Retaining the full spinors of three selected bound states does not remove those limitations. For a more complete independent treatment of the three asymptotic partitions using hyperspherical harmonics and different forces, see [Viviani et al., pp. 2–4](https://arxiv.org/pdf/2207.01433#page=2).

## Analytic integrals

Each spatial primitive is a normalized scalar Gaussian times zero, one or two solid harmonics. Write $x$ for the three Jacobi vectors, $A$ for the symmetric precision matrix acting on their indices and $v$ for a harmonic axis. The quadratic factor is

$$
\frac{H_m(v^Tx)}{\sigma_v^2},\qquad
H_m(y)=y^TT_my=\sqrt{\frac{4\pi}{15}}\,|y|^2Y_{2m}(\hat y),\qquad
\sigma_v^2=\frac{1}{2}v^TA^{-1}v.
$$

The five $T_m$ are symmetric and traceless with $\mathrm{Tr}(T_m^\dagger T_n)=\delta_{mn}/2$. Each solid harmonic has unit mean square after division by its variance. On the two-axis channel products the axes are independent in the primitive. The [angular code](../src/cf/solid.py) couples the individual nucleon spins and isospins before the permutation sum. For the tensor potential one more quadratic factor appears, from

$$
r^2 S_{12}=6\sum_m H_m(r)\sum_{a,b}T^*_{m,ab}\,\sigma_{i,a}\sigma_{j,b}.
$$

For a bra and a permuted ket with precision matrices $A$ and $B$, set $C=(A+B)^{-1}$. The scalar Gaussian overlap is $(8\det A)^{3/4}(8\det B)^{3/4}\det(C)^{3/2}$. Wick contractions of the remaining quadratics use edge covariances $v_i^TCv_j$. A contraction of a vertex with itself vanishes by tracelessness. The remaining graphs are disjoint cycles. A two-vertex cycle gives twice the trace of the two tensors. A longer cycle of length $k$ gives $2^k$ times the trace of the tensors in cycle order. The numbers of distinct graphs for zero through five vertices are 1, 0, 1, 1, 6 and 22. This counts every contraction, including the five-vertex tensor matrix element between two products that each have two D waves.

The [native kernel](../src/cf/solid.cpp) implements the following matrix elements.

- A Gaussian on the pair direction $d$ adds $\lambda dd^T$ to the precision. If $q=d^TCd$, the covariance changes by $-\lambda Cdd^TC/(1+\lambda q)$ and the determinant factor is $(1+\lambda q)^{-3/2}$. This also applies to the regulated pair tensor.
- The Coulomb integral is $\sqrt{2/(\pi q)}$ times the integral from zero to one over the polynomial with covariance $C-t^2 Cdd^TC/q$. Its maximum degree in $t$ is eight. Five-point Gauss–Legendre integration therefore suffices exactly in real arithmetic.
- For each cyclic three-body term we add the two corresponding rank-one shifts before taking the inverse. The spin and isospin doublet projectors are those of the original [central Hamiltonian](four_body.md).
- For the kinetic energy, differentiate the unnormalized Gaussian overlap under the free heat operator on the ket. The scalar part gives $3\,\mathrm{Tr}(ACB)$. The covariance derivative per edge for the negative Laplacian is

$$
-2(BCv_i)\cdot(BCv_j)
+2\,\mathbf{1}_{i\in\mathrm{ket}}\,v_i^TBCv_j
+2\,\mathbf{1}_{j\in\mathrm{ket}}\,v_j^TBCv_i.
$$

The solid polynomials are harmonic on their orthogonal axes. The product rule then gives the edge contribution for each graph. Normalization constants stay fixed under this differentiation.

The kernel sums the signed permutations of four particles. Where the individual pair factors are already antisymmetric, permutations related by internal exchanges on either side have equal signed integrals. We evaluate one representative with its multiplicity. [Tests](../tests/test_spinors.py) compare the unreduced 24-term sum with this calculation, reverse the order of the primitives, compare against independent scalar and single-D kernels, and recover the separate SS, mixed and DD norms at large separation. The probability carried by two internal D waves is $P_D^2$ for the separated deuterons.

## Scattering and stability

The [scattering solver](../src/cf/spinor_study.py) removes the known direct relative Gaussian overlap, kinetic, point Coulomb and intrinsic energy terms in each channel. It projects the remaining localized kernels into regular polynomials on a 40 fm interval and restores those direct terms there. The intrinsic energies subtracted and restored are identical. The weighted radial projection uses a 7 fm window and a relative singular-value threshold of $10^{-7}$. The effective ranks are recorded separately. The energy origin is the calculated two-deuteron threshold for each intrinsic basis.

Let $H,N$ be the resulting Hamiltonian and norm and $F$ the boundary-value rows. We use $N=LL^T$ and diagonalize $L^{-1}HL^{-T}=X\mathrm{diag}(E_\nu)X^T$. Within this finite scattering space we remove **no norm directions**. The two- and three-body bound-state eigensolvers have their own [metric treatment](intrinsic.md). With $U=FL^{-T}X$ we use

$$
D(E)=\left[U\,\mathrm{diag}\left((E_\nu-E)^{-1}\right)U^T\right]^{-1}.
$$

Each local crystal energy uses all poles. The [outgoing matching equations](coupled.md#all-orders-solution-and-checks) include repeated tensor transfers and returns to the incident wave. At each size we test the linear residual on the boundary sources at 40 eV. At the largest compact size we also solve $(H-EN)Y=F^T$ by symmetric indefinite factorization independently of the Cholesky reduction and compare $(FY)^{-1}$ with $D(E)$. Small residuals do not establish an accurate solution when the norm is poorly conditioned. The archive includes an estimated reciprocal condition number in the matrix 1-norm and [the independent comparison](../results/resolved/spinors/scattering/direct.csv).

We vary four aspects of the numerical description separately. The [sequence manifest](../results/resolved/spinors/scattering/sequence.csv) identifies the overlaps between scans.

| Scan | Variable | Held fixed |
| --- | --- | --- |
| Compact | 48, 96, 192, 320, 448, 600, 736, 896 functions per block | Five deuteron widths, 3 × 3 trimer grid, 15 relative widths, 64 polynomials |
| Intrinsic | 4, 5, 6, 7 deuteron widths paired with trimer grids from 2 × 2 to 5 × 5 | 192 compact functions per block, 15 relative widths, 64 polynomials |
| Relative | 9, 11, 13, 15, 17, 19, 21 relative Gaussian widths | 192 per block, five deuteron widths, 3 × 3 trimer grid, 64 polynomials |
| Polynomials | 40, 48, 56, 64, 80 per surface | 192 per block, five deuteron widths, 3 × 3 trimer grid, 15 relative widths |

Compact widths and directions follow the same nested Sobol sequence with seeds 13 and 110. The relative Gaussian sequence inserts widths between existing neighbors. The intrinsic width sets are independently optimized finite approximations. They need not be nested. The much larger isolated bound-state calculations provide a benchmark for these compact products. They do not enter the collision calculation. The largest compact, intrinsic and radial sizes have **not** been solved together.

The [matching calculation](coupled_replay.md) evaluates the two incident spins at each level of the same electronic paths. The driven event expectation divided by the pulse duration gives the average fusion rate. As the duration and positive work stay fixed on a given path and phase, successive event ratios equal successive rate ratios. For each of the 180 direct drives, we test a relative change below 1% in the total rate, gross gain and each of the two spin contributions to gain at each of the last three increases. We chose this diagnostic as a practical stability check. It is neither an uncertainty interval nor proof of convergence in the untested directions. A failure in one setting rules out a general stability claim for that sequence.

## Reproduction

After [installation](../README.md#run-it), use the following commands to rebuild all the matrices, including the [projected control](nested.md). The kernels need a C++17 compiler. A full rebuild requires several GB of RAM. To reuse the archived solutions, skip the first three Python commands and set the `--scattering` path in the loop to `results/resolved/$family/scattering`.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.intrinsic --out run/resolved/intrinsic --jobs 4
python -m cf.nested --out run/resolved/nested/scattering --jobs 4
python -m cf.spinor_study --out run/resolved/spinors/scattering --jobs 4
for family in nested spinors
do
    cf coupled --scattering "run/resolved/$family/scattering" --out "run/resolved/$family" --verify --refine --jobs 4
    python -m cf.thermal_stability --source "run/resolved/$family" --out "run/resolved/$family"
done
python -m cf.resolved_compare --source run/resolved --out run/resolved
```
