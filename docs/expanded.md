# Four-nucleon scattering with virtual breakup

The [study driver](../src/cf/continuum_study.py) varies the compact four-nucleon functions, internal cluster eigenstates, relative Gaussian widths and matching interval. The [results](../results/continuum/README.md) separate the numerical accuracy of the linear solves from the physical convergence of the crystal rates.

A [subsequent calculation](integrals.md) revisits the failed overlap matrices with higher-precision integrals and a larger basis. This page records the original 24 fm study.

## Nuclear inputs

The interaction is the same regulated, fitted two- and three-nucleon Hamiltonian as in the [previous spinor study](spinors.md). It includes the tensor interaction in the coupled equations. There is no fitted D–D rate, shift of the channel thresholds or four-nucleon counterterm. The basis changes while the force parameters stay fixed. This is a microscopic calculation with effective forces. Neither the Hamiltonian nor the chosen channel space is exact.

We keep all eigenvectors in the chosen S and D subspaces for the main run. The largest deuteron basis has seven radial scales in each partial wave. The triton and helion each have a grid of five scales in each of two Jacobi coordinates with four angular and spin components per grid point. This yields 14 deuteron states and 100 states for each trimer, including their ground states. The [spectrum table](../results/continuum/expanded/scattering/clusters.csv) includes the energies, orthonormality checks and projected eigenvalue residuals. The metric cutoff in the isolated solver removes no directions in these four compact grids.

The [closed channels](continuum.md) include either or both deuterons excited and a nucleon coupled to an excited trimer. At the largest size this adds 104 distinct deuteron-pair products plus 198 or 396 nucleon-trimer products per width. They affect the coupled solution virtually. At the energies of this study the only outgoing flux counted is $p+t$ or $n+{}^3\mathrm{He}$. We do not assign separate energy to any intermediate configuration.

An internal positive-energy pseudostate represents a portion of a continuum. The treatment omits, among other things, explicit odd-parity cluster excitations, spin-singlet two-nucleon continua and asymptotic elastic D-wave surfaces. The channel expansion is incomplete even with all the discrete eigenvectors in one grid.

## Radial matching

A weighted least-squares projection that worked in the earlier, smaller spaces gave negative norm pivots with the additional channels. An unweighted projection restored positive norms in our trial, but produced levels below $-35$ MeV relative to the D–D threshold. We rejected both trials. A negative norm has no physical interpretation, and the deep levels were inconsistent with the same interaction in a direct radial calculation.

The [new construction](../src/cf/expanded.py) keeps the antisymmetrized microscopic Gaussians directly in the interior up to $a=24$ fm. On $[a,R]$ with $R=40$ fm it uses a separate polynomial element with the free relative Hamiltonian, centrifugal term and point Coulomb interaction in each open channel. The interface and surface serve different purposes. The interface is where short-range exchange and rearrangement are assumed negligible. The surface is where the radial solution joins the exterior barrier calculation.

For each open channel $c$, let $t_c$ be its internal energy, $\kappa_c=\hbar^2/(2\mu_c)$, $Z_c$ the charge product times the Coulomb constant, and $\ell_c$ its relative angular momentum. Use the two bilinear forms

$$
M_I(u,v)=\int_I u v\,dr,\qquad
K_I(u,v)=\int_I\left\{\kappa_c u'v'+
\left[\frac{\kappa_c\ell_c(\ell_c+1)}{r^2}+\frac{Z_c}{r}\right]u v\right\}dr.
$$

The full-space direct contribution to each open Gaussian block is known analytically. Subtract $M_{[0,\infty)}$ and $K_{[0,\infty)}+t_c M_{[0,\infty)}$ and restore the same forms on $[0,a]$. Continue each interior Gaussian $g$ by $g(a)(1-x)/2$ outside, with $x=2(r-a)/(R-a)-1$. The 24 additional functions $P_i(x)+P_{i+1}(x)$ for $0\le i<24$ vanish at $a$ and have value 2 at $R$. Add both outer forms on all these continuations and functions including their cross terms. This enforces continuity without prescribing the derivative. Natural boundary values follow from the weak kinetic form. Finally subtract $2E_d N$ from the Hamiltonian to measure energies from the two-deuteron threshold.

Only the direct free terms are cut off. Antisymmetry, short-range kernels and closed products use their infinite-domain Gaussian integrals. Their tails beyond $a$ must be negligible for this approximation to hold. The radius scan measures sensitivity to that assumption and to the representation of the inner radial wave. The [radial tests](../tests/test_expanded.py) compare analytic Gaussian tail integrals and the free neutral S and D solutions at two interfaces.

A Cholesky factorization checks positive definiteness of the overlap $N$ and of $H+35\,\mathrm{MeV}\,N$ before accepting the full spaces. The second check detects anomalous deep levels in this model. This diagnostic is specific to the interaction in this study. A positive definite matrix has positive definite principal submatrices. Thus these checks also cover the nested subsets of a verified matrix. The reported reciprocal overlap condition estimate concerns the original coordinates.

With the larger cluster functions at 448 compact functions, the spin-two overlap failed Cholesky factorization at eight, nine and ten closed widths. With compact functions placed ahead of the closed products and those products sorted by width, the first nonpositive pivot was 5,494 in all three trials. Those trials contribute no rates. We chose a common six-width subset for the compact and intrinsic scans in both spins and tested a seventh width at 448 per block. Every excitation tier remains present. The smaller internal grid permits all ten widths. No four-body norm direction is silently discarded to repair a failed matrix.

## Solver and energy dependence

Signed permutation terms in [the native kernel](../src/cf/solid.cpp) are accumulated with an error-free addition and a correction for lost low bits. Individual integrals and the stored matrices are binary64. A [scaled, pivoted block factorization](signature.md) transforms the shifted system into a diagonal signature matrix in exact arithmetic, preserving both signs. We use that factorization for iterative correction with [two-word residuals](precision.md) in the original basis. Each residual evaluates $H$ and $EN$ separately. The solver accumulates corrections in two words and uses 50-decimal-digit arithmetic for the small inverse boundary response. This improves the solve for the supplied matrices. It cannot repair errors in force parameters, the choice of basis or the original integrals.

For each spin the [energy response](../src/cf/shifted.py) is based on the full finite matrix $A=H-E_*N$ with $E_*=40$ eV and the surface rows $S$. Define $X_0=A^{-1}S^T$, $X_{j+1}=\Delta A^{-1}N X_j$, $\Delta=60$ eV, $z=(E-E_*)/\Delta$. For the inverse logarithmic derivative matrix $G$ the local expansion is

$$
G(E)=S(H-EN)^{-1}S^T\simeq\sum_{k=0}^7 z^k G_k,\qquad
G_0=S X_0,\quad G_{i+j+1}=\Delta X_i^T N X_j.
$$

The last identity follows from symmetry. The code uses $i=j$ or $i=j+1$ for the coefficients of positive order. The central solution is refined and higher moments use repeated factored solves. The small real symmetric matrices are stored along with the reference energy, scale and upper limit. These are local energy coefficients. They do not represent the full spectrum at arbitrary energies. The loader keeps the earlier pole archives readable.

The expansion in collision energy introduces no expansion in tensor-force strength. The derivative $D=G^{-1}$ enters the original [coupled matching equations](coupled.md#all-orders-solution-and-checks). All repeated transfers and returns in the selected finite space remain coupled. The allowed interval is 0–100 eV. Compare fifth and seventh order for each partial current at 41 energies and use independent factorizations at both endpoints in both 1,600-function calculations. The latter solves have their own mixed-precision corrections. These checks cannot exclude every narrow pole between samples or error common to both constructions.

In a [rounding check](../results/continuum/expanded/scattering/rounding.csv) we modified each nonzero binary64 entry of the primary $H$ and $N$ by one representable step. For each matrix a separate vector of signs $v$ from seed 607 selected the direction $v_i v_j$. Symmetry was preserved. We solved the perturbed equations at 40 eV with the original preconditioner. This checks one perturbation pattern, without providing a worst-case error estimate.

## Scans and reproduction

The [manifest](../results/continuum/expanded/scattering/sequence.csv) maps each series to its cases. The [basis inventory](../results/continuum/expanded/scattering/convergence.csv) gives all dimensions, thresholds and zero-energy branch factors. Repeated cases are shared across series.

- The primary series uses the 7 and 5 × 5 internal grids and six closed widths. The compact blocks have 448, 736, 1,056, 1,216, 1,408 and 1,600 correlated Gaussians each. The separate 5 and 3 × 3 control uses ten widths and nine compact sizes starting at 320.
- At 448 per block we vary internal grids from 4 and 2 × 2 to 7 and 5 × 5, retaining all their pseudostates at six widths. These optimized grids are independent. They are not nested.
- Closed-width scans use 3–7 widths on the large grid and 4–10 on the control. In the control we also vary the number of excitations at ten widths, including zero, and vary open widths from 15 to 20. The interface moves from 23 to 26 fm in another control.
- The first 15 relative scales range geometrically from 0.60 to 12 fm. The closed widths use zero-based indices 0, 2, 4, 6, 8, 9 followed by 3, 7, 1, 5. Extra open widths bisect logarithmic intervals. The crystal stability tests follow the [driven](spinors.md) and [undriven](thermal_stability.md) definitions. A pass covers one sequence at its fixed inputs.

From an [installed checkout](../README.md#run-it), run the following commands. Matrix assembly requires a C++17 compiler, extensive dense linear algebra and several GB of free memory. For the [archived replay](extended_replay.md), replace the first Python command by copying the archived scattering directory into the new output directory.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=run/continuum/expanded
python -m cf.continuum_study --out "$out/scattering" --jobs 4
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache run/continuum/exteriors --verify --refine --jobs 4
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source run/continuum --out run/continuum --series expanded
```
