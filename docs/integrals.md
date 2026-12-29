# Precision and overlap in four-nucleon scattering

The [study](../src/cf/integral_study.py) separates errors in evaluating matrix elements, failures of the finite-radius overlap, linear dependence in larger bases and sensitivity to physical channels. The [crystal results](../results/integrals/README.md) report each test separately. We keep the [fitted Hamiltonian and coupled tensor interaction](expanded.md#nuclear-inputs), the 40 fm scattering surface and the crystal inputs fixed. The only open rearrangement products are proton plus triton and neutron plus helium-3.

## Which operations use higher precision?

The [native four-body kernel](../src/cf/solid.cpp) integrates the Gaussian spatial factors analytically. A [two-word number](../src/cf/twoword.cpp) stores a high and low binary64 component. A fused multiply-add recovers the product error. Addition uses an error-free sum of the high components, followed by accumulation of the low components and renormalization. Division and square root use residual corrections. The implementation uses explicit fused operations with compiler contraction and fast math disabled for both widened kernels. It provides additional significant digits without a guarantee of correct rounding.

| Mode in the archive | Calculation for each four-body matrix element |
| --- | --- |
| `binary` | Binary64 spatial integrals and compensated permutation sum, as in the preceding study. |
| `mixed` | Two-word spatial arithmetic throughout the deuteron-pair by deuteron-pair block. For the remaining products, use two words for the base determinant, inverse, scalar overlap, accumulation of interaction contributions and signed permutation sums. Round the base covariance to binary64 for the angular moments. The shifted three-body determinants and most moment algebra in these products remain binary64. |
| `wide` | Two-word spatial arithmetic in every block, including angular moments, kinetic derivatives, central, tensor, Coulomb and three-body terms. |

All modes start from the same binary64 widths, Jacobi transformations, angular coefficients, force parameters and quadrature data. They return binary64 arrays. Intrinsic two- and three-body calculations, normalization, contraction and storage remain binary64. The primary and enlarged calculations use `mixed`. We ran all three modes on the same control with 8 deuteron and 16 states per trimer, 192 compact functions per block, 15 open widths and 10 closed widths at a 26 fm join. [Element differences](../results/integrals/expanded/scattering/precision.csv) compare the scaled primitive entries against `wide` before cluster contraction. The [independent checks](../tests/test_wide_integrals.py) use 70 decimal digits for representative terms and include cancellation tests. The control cannot establish rounding errors in the larger systems.

The [radial correction](radial_precision.md) separately evaluates the removed Gaussian tails and the added polynomial element at 50 decimal digits with extra guard digits. The final correction is rounded once to binary64. The scattering solve uses the [signed factorization](signature.md), [iterative refinement](precision.md) and [local energy expansion](expanded.md#solver-and-energy-dependence) through seventh order. These operations address different sources of numerical error.

## Why the original overlap failed

A physical trial wavefunction must have positive norm unless it vanishes. The full-space microscopic norm and the finite-radius modification can be tested separately. For each of the two forms $A=N$ and $A=H+35\,\mathrm{MeV}\,N$, measure $H$ relative to two ground-state deuterons. The shifted form tests for implausibly deep states in this Hamiltonian. Eliminate the closed and compact coordinates $c$, leaving the open Gaussian coordinates $o$,

$$
B=A_{oo}-A_{oc} A_{cc}^{-1} A_{co}.
$$

We require positive Cholesky pivots in $A_{cc}$ and a positive reference $B$. Let $D$ be the change of direct radial terms, including the outer polynomials $p$. After eliminating them, the [interface check](../src/cf/integral_match.py) reports

$$
\mu=\lambda_{\min}\left(B+D_{oo}-D_{op}D_{pp}^{-1}D_{po},\,B\right).
$$

The outer polynomial block is a positive free form on the interval. A negative $\mu$ shows that the corrected form fails even when its uncut reference passes. The calculation removes free tails only for the open channels. It retains full-space exchange, coupling and closed-channel contributions. An inconsistent treatment of tails can spoil positivity. A positive margin alone cannot establish accurate radial matching.

With 448 compact functions per block, the spin-two failure at 24 fm persisted with widened integrals. The [scan](../results/integrals/expanded/scattering/margins.csv) identifies the interface contribution. We moved the join to 26 fm, checked both forms in both spins and restored the three rejected closed-width sets. No negative eigenvalue is replaced by a positive floor. The table distinguishes the closed-width scan using direct elimination from the open-width scan using a larger assembly. The two evaluations share a 15-width point. An `uncut_failure` denotes a failed reference form before the interface correction, so the relative margin is undefined.

The [open-channel scan](../src/cf/radial_scan.py) reuses the Schur complement of the interior collision matrix $H-EN$. Its Taylor coefficients include the energy dependence of the eliminated channels. We solve the reduced series after adding the interface and outer element. We check fifth against seventh order in each partial current on 41 energies from 0 to 100 eV. The 15-width, 26 fm solution also has a direct full-system counterpart. [Tests](../tests/test_radial_scan.py) compare the reduced equations to independent dense solutions. The 20-width trial failed the uncut check, so it supplies no rates.

We also tried [two projections](radial_projection.md) without the inner join. A pure mass projection failed the shifted-energy check. Using separate mass and energy projections gave strong dependence on the arbitrary shift in the Hamiltonian. The [projection diagnostics](../results/integrals/expanded/scattering/projection.csv) include these trials. Neither enters a crystal rate.

## Increasing the basis

The [manifest](../results/integrals/expanded/scattering/sequence.csv) defines the nested increases and shared cases. The [inventory](../results/integrals/expanded/scattering/convergence.csv) reports both ranks, channel energies, scattering lengths and spin-weighted zero-energy factors. All states of the finite internal S and D bases enter the [closed-channel products](continuum.md), including both deuterons excited at once. The [contraction](../src/cf/integral_basis.py) reuses common Gaussian integrals and applies the new eigenvectors at each step.

- The primary sequence increases the compact count per angular block through 448, 1,056, 1,408, 1,600 and 1,792. It uses 14 deuteron states, 100 states per trimer, 15 open widths, 10 closed widths and the 26 fm interface. Both spins keep every proposed direction.
- At 448 per block, vary the closed widths from 6 to 10 and separately enlarge the [internal grids](intrinsic_extension.md) through 20 deuteron and 112 states per trimer. The latter sequence has three nested additions. Ground states, excitations and thresholds change together.
- At the same compact count and original internal grid, vary the open widths from 12 to 17 at 26 fm and from 15 to 19 at 28 fm. Additional widths bisect logarithmic intervals. Vary the join in 1 fm steps over the accepted ranges through 30 fm. Extend the 19-width test to 38 fm to check whether a more distant join removes the sensitivity. As the join approaches the 40 fm surface, the finite Gaussian basis must represent almost the entire outgoing radial wave.

### Combining the two largest spaces

Combining the largest internal and compact bases at once [failed Cholesky](../results/integrals/expanded/scattering/joint.csv) in both spins. To study the near dependence, retain the full cluster sector, all surface functions and the first 448 compact functions in each angular block as a fixed subspace $f$. Denote the remaining proposed compact functions by $x$. Form the normalized residual Gram matrix

$$
G=D^{-1}\left(N_{xx}-N_{xf}N_{ff}^{-1}N_{fx}\right)D^{-1},
\qquad D_{ii}=\sqrt{(N_{xx})_{ii}}.
$$

Pivoted Cholesky ranks the remaining directions by the squared norm still independent of the accepted span. The [recorded indices](../results/integrals/expanded/scattering/selection.csv) are zero-based within $x$. We use prefixes with pivots at least $10^{-k}$ for $k=6,\ldots,10$. The choice uses only the overlap. We take the corresponding principal submatrices of the original $H,N$ and columns of the surface operator. We verify both positive forms for the largest accepted subset, which also covers its prefixes. The selected sequence tests response to this cutoff. It does not recover the excluded directions or demonstrate convergence of the unfiltered system.

A small residual for a specified matrix does not bound the error in forming that matrix. The [condition estimates](../results/integrals/expanded/scattering/metric.csv) reach below binary64 machine epsilon. BLAS reduction order, compiler and platform can change the weakest pivots. The archived responses make the crystal replay independent of those choices.

## Reproduction

From an [installed checkout](../README.md#run-it), use the following commands to replay the archived nuclear responses. The electronic paths and drive inputs are the same as in the [preceding study](extended_replay.md).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=run/integrals/expanded
mkdir -p "$out/scattering"
cp -R results/integrals/expanded/scattering/. "$out/scattering/"
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache run/integrals/exteriors --jobs 6 --verify --refine
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source run/integrals --out run/integrals --series expanded
python -m cf.integral_figure run/integrals
```

To rebuild the nuclear responses, replace the copy command with the following command in a fresh output directory. A C++17 compiler and substantial memory are required. A single dense 13,893-square binary64 matrix takes about 1.44 GiB, and multiple matrices and primitive arrays coexist. Allow tens of GiB of available memory. The archived calculation used staged matrix blocks and reused intermediates. The driver assembles the same primitive union in memory, so floating-point reduction order can differ.

```sh
python -m cf.integral_study --out "$out/scattering" --jobs 6
```

The optional `--all-wide` applies the widest spatial kernel to every large four-body block. We used the widest kernel throughout only for the smaller precision control. To repeat the focused checks on the shipped results, run

```sh
python -m pytest -q tests/test_wide_integrals.py tests/test_radial_precision.py \
    tests/test_radial_projection.py tests/test_radial_scan.py tests/test_intrinsic_extension.py \
    tests/test_integral_basis.py tests/test_integral_study.py tests/test_integral_archive.py
```
