# A microscopic calculation of one D–D fusion partial wave

The [subsequent tensor calculation](tensor.md) adds the spin-quintet contribution to the singlet results described here.

## Scope

We solve a four-nucleon Schrödinger equation for the coupled channels $d+d$, $p+{}^3\mathrm{H}$ and $n+{}^3\mathrm{He}$ in the $J^\pi=0^+$ sector with total orbital angular momentum zero and total spin zero. There are two protons and two neutrons throughout. Antisymmetrization and the interparticle interactions couple the different cluster partitions. The outgoing flux determines the reaction probability. No D–D reaction cross section, screening length, absorption strength or experimental astrophysical S factor enters this calculation.

This is a **truncated microscopic calculation**. Its low-energy effective nuclear interaction has parameters determined from other observables. The interaction is central. It cannot describe the important $J^\pi=2^+$ transition from the spin-quintet D–D S wave into outgoing D waves. [Arai et al., Fig. 4](https://doi.org/10.1088/1742-6596/436/1/012024) show why this tensor coupling matters. For a check on the total rate we separately use [published chiral four-body results](chiral.md) including tensor forces. Adding that benchmark to the new calculation would count the singlet twice.

The [crystal calculation](nuclear.md) supplies a different entrance wave and local collision energy for every level of every crystal. The short-range nuclear Hamiltonian is common to them all. We assume the electrons are effectively stationary across tens of femtometres. We omit the rare radiative branch, magnetic forces, explicit pion degrees of freedom, external nuclear polarization, relativistic dynamics and feedback of the reaction products on the solid.

## Hamiltonian

[Avraham and Bazak, Eqs. 1–3 and Table I](https://arxiv.org/pdf/2509.11180#page=2) specify the finite-cutoff leading-order pionless effective field theory used in [the implementation](../src/cf/pionless.py). We adopt their couplings and regulators. They fitted the two-body interactions to singlet and triplet scattering lengths and effective ranges. Three-body inputs used triton, helion and alpha binding energies. These are checks of the implementation, so agreement with those energies cannot establish accuracy for a reaction observable. Their treatment of trapped elastic spectra is different from the outgoing-wave problem solved here.

We use orthonormal Jacobi coordinates $x$ with the center of mass removed, a common nucleon kinetic coefficient $\hbar^2/(2m_N)=20.735$ MeV fm², and $e^2=1.44$ MeV fm. With $g_\Lambda(r)=\exp(-\Lambda^2r^2/4)$, the potential energy is

$$
V = \sum_{i<j}
\left[
 C_s g_{\Lambda_s}(r_{ij})P_{01}
 +C_t g_{\Lambda_t}(r_{ij})P_{10}
 + \frac{e^2 q_iq_j}{r_{ij}}
\right]
+D\sum_{i<j<k} P_{1/2,1/2}
\sum_{\rm cyc}g_{\Lambda_3}(r_{ij})g_{\Lambda_3}(r_{jk}).
$$

Here $P_{ST}$ projects onto spin and isospin for each indicated pair or triple. $q$ is 1 on protons and 0 on neutrons. The three cyclic terms run over the common vertex. The regulator includes no normalization prefactor.

| Term | Coupling (MeV) | Cutoff (fm⁻¹) |
| --- | ---: | ---: |
| Two-body singlet | −31.246 | 1.11479 |
| Two-body triplet | −67.599 | 1.29624 |
| Three-body | 16.4 | 1.78885 |

## Matrix construction

A scalar Gaussian has the form $\exp(-x^T A x/2)$ with a real positive matrix acting on Jacobi indices. Each spin and charge tensor is projected with the idempotent antisymmetrizer $\mathcal A_N=\sum_p(-1)^p P_p/N!$. The code enumerates all 24 permutations for four particles. A two-spin triplet projector is $(1+P_{ij}^\sigma)/2$ and the singlet projector has the opposite sign. For three spins the doublet projector is $1-(P_{ij}^\sigma+P_{jk}^\sigma+P_{ki}^\sigma)/3$. The same expressions apply to isospin. The basis has fixed total charge and uses the isospin-doublet components of the three-body clusters.

For two normalized Gaussians $A,B$ in $n=N-1$ Jacobi vectors, with the ket already permuted, define $C=(A+B)^{-1}$. The spatial overlap and kinetic matrix element divided by the overlap are

$$
\mathcal N=\left(\frac{2^n\sqrt{\det A\,\det B}}{\det(A+B)}\right)^{3/2},
\qquad T/\mathcal N=3\frac{\hbar^2}{2m_N}\operatorname{Tr}(ACB).
$$

For a relative coordinate $d^T x$, let $v=d^T C d$. The mean inverse distance is $\sqrt{2/(\pi v)}$ and the mean regulator is $(1+\Lambda^2 v/2)^{-3/2}$. For two regulators on a triple replace the scalar inside the parentheses by the determinant of $I+\Lambda_3^2 V/2$ using the two-coordinate covariance matrix $V$. The [C++ kernel](../src/cf/gaussian.cpp) evaluates these expressions and multiplies by the projected spin and charge coefficients. It pads lower-dimensional matrices with unit spectator widths and removes their kinetic contribution.

The primary deuteron uses ten widths between 0.36 and 12 fm in its orthonormal coordinate. Triton and helion each use a 6 × 6 product grid with both pair spin couplings. The internal eigenvectors are normalized in the projected metric. A product of two deuterons is multiplied by $\sqrt{3}$ because its separated direct norm is $2(2!)^2/4!=1/3$. Each three-plus-one channel has factor 2 since $3!/4!=1/4$. The [tests](../tests/test_pionless.py) check both separated limits.

The 22 radial cluster functions per channel span Gaussian widths from 0.60 to 12 fm. Another 850 compact configurations with independent pair correlations and either spin coupling describe distortions. These are generated with a scrambled Sobol sequence of fixed seed, with pair coefficients log-uniform between 0.025 and 2.25 fm⁻². They are square-integrable internal functions without an asymptotic surface amplitude. The calculation omits other angular structures and explicit excited or breakup channels. Breakup is energetically closed in the energy interval used, but virtual excitations can still matter.

## Interior and exterior waves

We use a variant of the microscopic R-matrix construction described in [Arai et al., Section II](https://arxiv.org/pdf/1106.3391#page=4). Direct continuation of a finite set of decaying Gaussians to a large surface gave unstable results for open channels. The [implemented projection](../src/cf/four_body.py) separates short-range rearrangement and exchange from long-range relative motion.

1. Contract the infinite-space matrix elements with the cluster eigenvectors. Subtract the known separated-cluster norm, relative kinetic energy, threshold and point Coulomb matrix in each direct block. The reduced radial functions $u_i(r) \propto r\exp(-a_i r^2/2)$ are normalized with $dr$ in the physical separation coordinate.
2. Represent the full channel wave on $[0,R]$ by 72 functions $P_i(z)+P_{i+1}(z)$, $z=2r/R-1$, with Legendre polynomials $P_i$. They vanish at zero and allow free values at $R$. Integrate the norm, derivative bilinear form and point Coulomb term with 192 Gauss–Legendre nodes. Use this representation for the free channel operators throughout the interval.
3. Only for the residual interaction and norm kernels, project each polynomial onto the radial Gaussian span by least squares weighted with $\exp[-r^2/(2w^2)]$, $w=7$ fm. Keep singular values above $10^{-7}$ of the largest. Apply this map on both sides of each kernel. This is a numerical approximation. It may distort the tails of the exchange interaction. The [variations](../results/nuclear/scattering/convergence.csv) change the projection width, polynomial degree, channel radius, basis and norm cutoff. A short Gaussian span can change the transfer substantially.
4. Measure energy relative to the calculated two-deuteron threshold. Remove metric modes below $10^{-11}$ of the largest. Reject substantial negative norm eigenvalues. Diagonalize the symmetric interior problem in the retained space. The weak kinetic form $\kappa_c\int u_i' u_j'\,dr$ includes the surface term needed for matching. Here $\kappa_c=20.735/\rho_c$ MeV fm², with $\rho_c=1$ for D–D and $3/4$ for the other channels.

With surface residues $U_{c\nu}$ and interior eigenvalues $E_\nu$, the weak-form Green matrix is

$$
G_{cc'}(E)=\sum_\nu\frac{U_{c\nu}U_{c'\nu}}{E_\nu-E},\qquad
D(E)=G(E)^{-1},\qquad
D\,u(R)=\operatorname{diag}(\kappa_c)\,u'(R).
$$

The archive stores these poles and residues. They allow a new scattering solution at each local energy without rebuilding the energy-independent Hamiltonian. The proton channel uses the outgoing Coulomb logarithmic derivative. Integrate $L'=e^2/(\kappa r)-k^2-L^2$ inward with the outgoing large-distance series through inverse power 12. The neutron derivative is $ik$. The outgoing energies are $E$ plus the respective energy releases from the cluster binding energies.

Set the incoming channel's surface value to one. For exit indices $x$ and D–D index 0, solve

$$
[D_{xx}-\operatorname{diag}(\kappa_x L_x^{(+)})]b=-D_{x0},
\quad
L=\frac{D_{00}+D_{0x} b}{\kappa_0},
\quad
\beta_x=\frac{\kappa_x}{\kappa_0}\operatorname{Im}L_x^{(+)}|b_x|^2.
$$

Flux conservation requires $\sum_x\beta_x=-\operatorname{Im}L$. The [tests](../tests/test_four_body.py) also check the full three-channel collision matrix for unitarity and reciprocity using independent Coulomb functions.

## Free-space diagnostic

For $b_C=e^2/\kappa_0$, the zero-energy Coulomb solutions are $f=\sqrt{r/b_C}\,I_1(2\sqrt{b_Cr})$ and $g=2\sqrt{b_Cr}\,K_1(2\sqrt{b_Cr})$. Matching $f-a_Cg$ gives the complex Coulomb-modified length $a_C=(f'-Lf)/(g'-Lg)$. Its partial loss is $B_x=\beta_x/|g'-Lg|^2$. The sum equals $-\operatorname{Im} a_C$.

For the singlet contribution to the **unpolarized incident beam** the threshold S factor is $(8\pi^2/9)e^2 B_x$ in MeV fm². Multiply by 10 to obtain keV b. The incident identical-particle factor 2 arises from symmetrizing the plane wave and the spin weight is 1/9. The crystal radial state already has unit probability. Its rate uses 1/9 for independent unpolarized site spins, without a second incident-wave factor. These S factors are diagnostics only. They do not normalize the crystal reaction.

## Reproduction

Use the [project installation](../README.md#run-it) and a C++17 compiler on Linux or macOS. The command builds the integral kernel in a temporary directory. Set `CXX` to the compiler executable if necessary. Rebuilding includes the sensitivity calculations and can take several minutes. The archived pole replay needs only the standard Python dependencies.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.four_body --out run/nuclear/scattering
cf nuclear --scattering run/nuclear/scattering --out run/nuclear --verify --refine --plot --jobs 2
```
