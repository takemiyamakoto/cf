# Restricting both sides of the nuclear interaction

[Results for ten crystals](../results/restricted/README.md) · [Independent scalar integrals](restricted_overlap.md) · [Calculation driver](../src/cf/restricted_study.py)

The [previous calculation](paired.md) integrated the direct free radial terms up to a matching radius and retained the remaining microscopic terms over all space. A deuteron exchange or a change of partition can move the bra and ket across different boundaries. This study tests whether removing estimates of those exterior contributions stabilizes the rates.

There are two distinct calculations. The [scalar benchmarks](restricted_overlap.md) explicitly restrict both physical separations inside the permutation integrals. The scattering calculation uses a **finite projection on the open channels**. The benchmark supplies an independent test of that projection for 12 overlaps. It supplies no fitted parameter or correction factor.

## Open-channel reduction

The [uncut data](../results/restricted/reduced/) consist of 20 reductions for $J=0,2$. Each covers the internal basis, compact functions and excited channels of the [paired calculation](paired.md#intrinsic-states-and-open-channels). The full two-word matrices have already undergone separate Schur eliminations for the overlap, the shifted Hamiltonian and the scattering pencil. The latter has eight coefficients through order seven in $z=(E-40\,\mathrm{eV})/(60\,\mathrm{eV})$.

For each reduced form or coefficient $A$ we construct the corresponding direct free radial form $F$ on the full half-line. The diagonal blocks use the correct orbital angular momentum, relative mass, point charge and two-word channel threshold. In order, the free terms are

$$
M,\quad H_f+35\,\mathrm{MeV}\,M,\quad
H_f-E_0 M,\quad -\Delta E\,M,\quad 0,\ldots,0,
$$

with $E_0=40$ eV and $\Delta E=60$ eV. The residual $V=A-F$ includes the effects of eliminating internal states as well as exchange, rearrangement, interactions and finite-size corrections. Calling $V$ a pure exchange kernel would misidentify much of it. For the first two forms the eliminated vectors differ from the scattering solution.

For an open channel with angular momentum $\ell$, the normalized radial functions are

$$
g_i(r)=c_i r^{\ell+1}e^{-w_i r^2/2}, \qquad
c_i^2=\frac{2w_i^{\ell+3/2}}{\Gamma(\ell+3/2)}.
$$

Let $M_{ij}=\langle g_i,g_j\rangle$ on the full half-line, $M_>$ the same integral over $r>s$, and $n=18$. To represent exterior functions of rank $t$, choose columns $C$ whose combinations of $g_i/r^{\ell+1}$ vanish to order $n-t$ in $r^2$ at the origin. On each consecutive window of $n-t+1$ widths the nonzero entries are proportional to

$$
C_{ik} = \frac{1}{c_i\prod_{j\ne i}(w_i-w_j)} ,
$$

where the product stays inside that window. The barycentric identity for polynomials of degree below $n-t$ gives the cancellations. These columns concentrate weight away from the origin. They can retain some interior amplitude.

The [radial map](../src/cf/restricted_match.py) subtracts the least-squares fit of the exterior part of each function in this span,

$$
T_t=I-C(C^T M C)^{-1}C^T M_>.
$$

It applies to the entire 18-function set before selecting the requested open widths. $T_0=I$ reproduces the previous join. At $t=18$, $T=M^{-1}M_{<}$ where $M_{<}=M-M_>$. The full-rank fit still approximates a hard cutoff in a finite smooth space.

For all channels together $T$ is block diagonal, with independent entrance and product radii. The restricted form is

$$
A_{\rm trial} = F_{<}+T^T V T.
$$

$F_{<}$ uses the direct interior weak kinetic form, angular term, Coulomb field and mass integral. The code adds $T^T V T-V$ to the previous two-word calculation $A-F_>$. The boundary values used for matching stay those of the original interior radial functions. The map is independent of energy, so the same operation applies coefficient by coefficient.

**Scope.** This projection acts after the internal elimination. The closed and compact basis functions still extend over their original domains. The operation cannot recover all restricted microscopic, angular, kinetic or boundary integrals from the archived reduced matrices. Projecting the correction onto each open leg can also distort cancellations between the direct term and the eliminated sectors.

## Stability checks

The [screen](../results/restricted/expanded/scattering/screen.csv) crosses 13 common radii from 24 through 36 fm, four entrance and four product sizes from 15 through 18, and eight projection ranks. Zero in both failure columns means positive Cholesky pivots in both forms for that spin. Otherwise the index identifies the first failed pivot. A successful pivot column gives the smallest ratio to the corresponding original diagonal. The optional threshold column gives $(2J+1)S_J(0)$ in keV·b for successful equal-width checks through 17. A single passing spin cannot authorize a crystal replay.

The [reference case](../results/restricted/expanded/scattering/primary.npz) uses the earlier 32 fm join with 16 widths in each channel. Two is the smallest tested rank permitting those widths as far inward as 28 fm in both spin sectors. This choice enables a longer comparison and does not establish an optimal projection. The [sequence](../results/restricted/expanded/scattering/sequence.csv) includes the unchanged join at rank zero, independent changes in the entry and exit radii, and scans of cluster, closed and open basis sizes. The solver enforces positive currents across 41 energies and relative changes below $10^{-7}$ between degrees five and seven. It transports each solution to 40 fm in the free exterior before [crystal replay](extended_replay.md).

## Why the full projection fails

Let $B$ denote the uncut Schur complement at a collision energy of $-35$ MeV and let $B_f$ be its free counterpart. On the entrance block the full projection gives

$$
B_{\rm trial} = T^T B T + 35\,\mathrm{MeV}\,(M_{<}-T^T M T)
 +\kappa(K_{<}-T^T K T)+e^2(U_{<}-T^T U T),
$$

where $K$ is the radial derivative form and $U$ the point $1/r$ form. The first term is positive on the directions checked. The mass difference is positive semidefinite by orthogonal projection in $L^2$. That argument gives no sign for the derivative difference. A sharp cutoff changes the derivatives and the projected function still has radial structure outside the intended interval.

The [independent calculation](../src/cf/restricted_witness.py) uses lower incomplete gamma integrals and 80 decimal digits. It finds the smallest generalized eigenvalue in the 16-dimensional D–D block at 32 fm relative to $M_{<}$ and evaluates the resulting vector using the actual two-word solver matrices. Coefficients and individual contributions are in [energy_witness.csv](../results/restricted/expanded/scattering/energy_witness.csv). The negative signs persist without adding any product-channel components to the trial vectors. These values diagnose a numerical approximation. They are **not binding energies**.

A second check [tapers the projection](../results/restricted/expanded/scattering/taper.csv) over an interval $[s-w,s]$, leaving the direct weak form unchanged. The taper equals one before the interval, $1-10x^3+15x^4-6x^5$ within it for $x=(r-s+w)/w$, and zero afterwards. Polynomial Gaussian moments give the projected cross mass analytically. All 12 positive widths from 2 to 24 fm still give a negative direction in each spin.

## Precision and reproduction

The projection uses 80-digit Gaussian geometry and two-word matrix contractions. The independent scalar reference defaults to 50 digits with guard digits. Force parameters, widths, spin inputs, parts of the original factorizations, the stored responses and the electronic and vibrational calculations retain the [earlier precision limits](paired.md#crystal-inputs-and-limits). The [50-digit readout](precise_replay.md) checks reaction observables given these inputs. It cannot establish physical convergence.

From an [installed checkout](../README.md#run-it), use a new output directory. The [numeric archives](../src/cf/restricted_archive.py) store both triangles losslessly, including low-word differences. The loader checks dimensions, widths, energy window and refinement diagnostics. Loading requires no Python object deserialization.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=run/restricted/expanded
python -m cf.restricted_study --source results/restricted/reduced --out "$out/scattering"
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache run/restricted/exteriors --jobs 6 --verify --refine
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source run/restricted --out run/restricted --series expanded
python -m cf.precise_replay --source "$out" --cache run/restricted/exteriors --jobs 6
python -m cf.restricted_figure run/restricted
```

The first command after setting `out` rebuilds the scalar and projection checks, sign diagnostics, screen and 72 nuclear solutions. The [independent endpoint refactorizations](../results/restricted/expanded/scattering/endpoints.csv) need the original large matrices. For a full rebuild including these checks, replace the `--source` command above with

```sh
python -m cf.restricted_study --scratch run/restricted/integrals \
    --save-reduced run/restricted/reduced --out "$out/scattering" --jobs 6
```

The full build also writes the original spectra and closed-width witness. Use a C++17 compiler, tens of GiB of available RAM and separate scratch space for the integral blocks. Worker counts and numerical libraries can affect low words. The archived run used the uncut [paired spectra](../results/paired/expanded/scattering/spectra.csv) and matrix reductions, then re-factored the corresponding microscopic matrices at 0 and 100 eV for the new rank-two check.

```sh
python -m pytest -q tests/test_restricted*.py tests/test_paired*.py
```
