# Keeping internal S and D waves together

The [bound-state solver](../src/cf/intrinsic.py) calculates a simultaneous S and D eigenvector for each of the deuteron, triton and helion. Its two components keep their relative phase and probability. This allows a four-body calculation to form products such as two internal D waves or a triton D wave times a relative D wave. In the [previous calculation](coupled.md#projection-of-the-asymptotic-clusters), the separated products used scalar projections and a correction for the lost binding.

There are two sets of states.

* The [basis study](../results/resolved/intrinsic/convergence.csv) compares nested expansions and the effect of adding explicit correlations between Jacobi coordinates. All vectors are available for inspection.
* The [compact expansions](../results/resolved/intrinsic/compact.csv) use smaller sets of widths chosen by varying the binding energy. They make complete products of **these finite states** practical for the four-nucleon solver. The energies of the larger expansions do not replace their own energies.

This calculation addresses the scalar-projection error. It retains a specific spin, isospin and orbital basis for each cluster and a finite number of Gaussians. It does not establish convergence of a four-body reaction or include all possible virtual excitations.

## Interaction and eigenvectors

The two-nucleon interaction is the [coupled Gaussian model](coupled_nn.md). The spin-singlet and Coulomb terms and three-nucleon regulator follow the [few-body Hamiltonian](four_body.md#hamiltonian). We fix the three-nucleon strength at −18.684198418375367 MeV, the value fitted to the triton in the [previous primary basis](../results/coupled/scattering/convergence.csv). It stays fixed for both charge states and at every size. The triton energy can therefore move away from −8.48 MeV as the basis improves. No fusion observable enters the bound-state calculation.

Write $N$ for the antisymmetric norm matrix and $H$ for the Hamiltonian. The two orbital components are orthogonal, so $N$ is block diagonal. In each block we remove metric eigenvalues smaller than $10^{-11}$ times the largest and form $X$ from the surviving eigenvectors divided by their square roots. The minimum eigenpair of $X^T H X$ gives $c=Xv$ with $c^TNc=1$. The D probability is $c_D^TN_{DD}c_D$. The archived `residual_mev` is $\lVert X^T(H-EN)c\rVert_2$, which tests the eigensolver inside the selected subspace. It does not bound the error in the omitted space.

### Deuteron

Let $x=r/\sqrt{2}$ be the mass-scaled Jacobi separation, $a_i=1/b_i^2$, and $\ell=0,2$. The normalized reduced radial functions for physical separation $r$ are

$$
f_{\ell i}(r)=p_{\ell i}r^{\ell+1}\exp(-a_i r^2/4),\quad
p_{\ell i}^{-2}=I_{2\ell+2}(a_i/2),\quad
I_q(z)=\frac{\Gamma((q+1)/2)}{2z^{(q+1)/2}} .
$$

The matrix element of $r^k\exp(-\Lambda^2 r^2/4)$ between radial functions is
$p_{\ell i} p_{\ell'j} I_{\ell+\ell'+2+k}((a_i+a_j+\Lambda^2)/4)$.
For equal orbital momentum the radial kinetic term including the centrifugal energy is
$K(\ell+3/2) a_i a_j N_{ij}/(a_i+a_j)$ with $K=41.47$ MeV fm².
The triplet central interaction acts in both blocks. The tensor angular matrix in S,D order is

$$
\begin{pmatrix} 0 & \sqrt{8} \\ \sqrt{8} & -2 \end{pmatrix}.
$$

The basis study uses 5, 9, 17, 33 and 65 logarithmically spaced widths between 0.28 and 18 fm. With 17 widths the binding is 2.22457489 MeV. At 33 and 65 widths it is 2.22457500 MeV and the D probability is 0.0481402241. The [independent differential equation solution](coupled_nn.md) gives the same values at this precision. The `ode_distance` column compares both radial components with the numerical differential equation solution on $0\le r\le120$ fm using Simpson quadrature with a 0.01 fm step.

### Triton and helion

We use the [three-nucleon matrix elements](coupled.md#binding-and-force-parameters) with the spectator factored out. A spatial scalar has the form $G_A(x)\propto\exp(-x^TAx/2)$ in the two mass-scaled Jacobi vectors. For the D component multiply it by

$$
\sqrt{4\pi/15}\,|y|^2 Y_{2m}(\hat y)/s_A,\qquad
y=u^Tx,\qquad s_A=u^TA^{-1}u/2.
$$

Each scalar Gaussian is normalized before antisymmetrization. All terms use the idempotent three-particle antisymmetrizer with the spin and charge tensors included. The S sector couples spin 1/2 and the D sector couples spin 3/2 to total angular momentum 1/2. The convention is Condon–Shortley with the orbital momentum first. The S labels index `pionless.spin_states(3)`, which supplies both spin and isospin. The D labels select only the isospin vector, with label 1 for the triton and 3 for the helion. Its spin vector is the fully symmetric quartet. A deuteron instead uses the triplet spin and isospin singlet in both waves.

For diagonal $A$ the two widths range from 0.47 to 5.4 fm and 0.5 to 5.9 fm. We take products of 3, 5, 9 and 17 logarithmically spaced values per direction. For each width pair we keep both scalar spin couplings and the two D axes $u=(1,0),(0,1)$. The mixed term from a third axis $(1,1)$ is odd under exchange of nucleons 1 and 2. Their spin is symmetric and their isospin antisymmetric. Applying the antisymmetrizer therefore eliminates this mixed term exactly. The remaining contributions are the first two axes weighted by their respective variances divided by the sum. The [tests](../tests/test_intrinsic.py) check equality of the complete norm and Hamiltonian matrices after this change of basis.

A fixed angular family can appear stable while missing spatial correlations. We extend the $17\times17$ grid with 16, 32, 64 and 128 extra matrices of the form

$$
A=\begin{pmatrix}b^{-2} & z/(bc)\\ z/(bc) & c^{-2}\end{pmatrix}.
$$

The length scales $b,c$ range from 0.36 to 7 fm logarithmically, and $z$ runs from 0.05 to 0.85. These are prefixes of one scrambled Sobol sequence with seed 62. For these extra terms the third D axis is included because the spatial Gaussian itself changes under exchange. The final expansion has 834 S and 962 D terms before removing nearly null directions.

The `distance` column compares successive normalized wavefunctions after aligning their signs. It uses the common three-body metric for triton and helion states and radial quadrature for the deuteron. The spinor can still move substantially when the energy has started to stabilize. For instance, extending the triton from the diagonal $17\times17$ grid to 16 correlated matrices changes the binding by about 11.8 keV and moves the normalized vector by 0.00855. Increasing from 64 to 128 correlated matrices still shifts the binding by 44 eV. These differences concern the given interaction and basis family.

The same force strengths give the following last two steps in the correlated basis. The quoted changes are the differences in binding energy, with no extrapolation to an infinite space.

| State | 64 extra, MeV | 128 extra, MeV | Change, eV | Final D probability |
| --- | ---: | ---: | ---: | ---: |
| Triton | 8.52970003 | 8.52974354 | 43.5 | 0.06330286 |
| Helion | 7.80129661 | 7.80134242 | 45.8 | 0.06357979 |

## Compact widths

The [width constants](../src/cf/intrinsic.py) are stored in fm so a repeat calculation uses exactly the same basis. They are a numerical choice. Only the energy of an isolated cluster enters the search.

* For each small deuteron basis we started from a geometric grid between 0.55 and 8 fm. We minimized the lowest simultaneous S,D eigenvalue over logarithmic widths with SciPy BFGS, a tolerance of $10^{-8}$ and at most 120 iterations. We sorted and rounded the resulting trial scales to eight decimal places. They are useful trial states without a guarantee of global optimality.
* For the three-body systems we selected ordered subsets of the two 17-point grids by coordinate descent on the triton ground energy. The initial zero-based indices on each axis were `np.linspace(2,15,count).astype(int)`. We swept first the pair widths and then the spectator widths, considering every index between the two neighboring selections, keeping the lowest energy. We stopped after six sweeps or when a full sweep gave no improvement. The same scales are used for the helion. The norm cutoff excludes null directions during the search.

The compact widths are optimized independently at each size, so successive compact sets need not be nested. The larger, nested calculation is a separate check on the bound states. Its substantially higher precision cannot be assigned to a scattering calculation using the compact states.

## Reproduction and archive format

From an [installed checkout](../README.md#run-it) with a C++17 compiler, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.intrinsic --out run/intrinsic --jobs 3
python -m pytest -q tests/test_intrinsic.py
```

Each row of the two CSV files identifies a compressed NumPy archive. The arrays `s_widths` and `d_widths` contain the precision matrices $A$ in fm⁻². The corresponding `*_axis`, `*_labels` and `*_coeff` arrays identify the solid harmonics, spin or isospin labels and signed expansion weights. The S axis is unused. Read them with `cf.intrinsic.load(path)`. The coefficients include the common normalization in the antisymmetric metric. Renormalizing either component on its own would change the state.
