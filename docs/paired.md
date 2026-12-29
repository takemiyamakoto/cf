# Larger cluster bases and independent radial joins

[Results and crystal rates](../results/paired/README.md) · [Driver](../src/cf/paired_study.py) · [Raw diagnostics](../results/paired/expanded/scattering/)

The calculation asks whether D–D reaction rates stabilize as the internal cluster spaces grow and we move the boundary between the interacting nuclear system and freely propagating Coulomb channels. These are independent tests. In particular, moving a surface within a region **already assumed free** gives a precision check. It cannot establish the range over which that assumption holds.

We retain the [calibrated interaction](coupled_nn.md), partial waves and primary proton–triton and neutron–helium-3 branches of the earlier study. The nuclear problem is common to the crystals. Their electronic potentials, vibrational states and drives supply different incident energies and amplitudes. The calculation contains a finite set of pseudostates for virtual breakup. It is neither a complete scattering continuum nor a calculation of the interaction from quark dynamics.

## Intrinsic states and open channels

The [cluster solver](cluster_ladder.md) uses analytic 50-digit deuteron integrals, two-word trimer integrals, generalized eigenvectors refined against both words of the matrices, and the resulting ground-state energies and coefficients including their remainders. The [spectra](../results/paired/expanded/scattering/spectra.csv) include every eigenvalue. The two diagnostics labelled `rounded` describe the exported high words alone.

| Grid | Deuteron | Each three-body cluster | Excited symmetric D–D products per width | Excited states per product channel per width |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 20 | 112 | 209 | 111 |
| 4 | 22 | 116 | 252 | 115 |
| 5 | 24 | 120 | 299 | 119 |
| 6 | 26 | 124 | 350 | 123 |
| 7 | 26 | 128 | 350 | 127 |
| 8 | 26 | 132 | 350 | 131 |
| 9 | 26 | 136 | 350 | 135 |

For spin $J=0,2$ the open channels contain one S-wave entrance and $2+J$ outgoing waves with orbital angular momentum $J$. There are two spin couplings for each exit at $J=2$. With $n_d,n_t$ internal ranks, $d,p$ open radial counts and $c$ closed widths, the microscopic dimension is

$$
d+(2+J)(p+448)+c\left[\frac{n_d(n_d+1)}2-1+(2+J)(n_t-1)\right].
$$

The 448 compact four-body functions per angular block are fixed at the value in the [previous internal-basis tests](integrals.md). The previous compact scan reached 1,792 at smaller intrinsic ranks. That scan cannot certify the new compact truncation. The two main radial configurations retain 15 lengths through 12 fm at a 26 fm join, or 16 through 15 fm at 32 fm. For sensitivity tests we also add lengths of 22 and 36 fm. The closed functions use the first $c$ lengths of the original grid in order. Their nonsingular triangular transformation whitens the infinite radial overlap before the large factorization.

## Two-word assembly

[Block generation](../src/cf/paired_basis.py) forms the primitive union once per spin. All four-body blocks retain high and low words for both overlap and Hamiltonian. The [direct kernel](../src/cf/solid.cpp) handles the original D–D blocks. The [grouped kernel](../src/cf/grouped.cpp) reuses integrals for identical spatial Gaussians with distinct angular and charge weights. It applies the original permutation masks and graph weights. Small independent calculations compare both paths and test analytic moments.

For a cluster coefficient matrix $C$, solve $C^T x=e_0$ for the ground-state dual. If $g$ and $p$ are the scaled product ground vector and dual, $p^Tg=1$. The [product transform](../src/cf/product_basis.py) uses the columns $e_i-gp_i$ with the largest-magnitude component of $p$ omitted. These span the entire excited product space in that finite grid. Symmetric deuteron products include the multiplicity $2-\delta_{ij}$. This change of coordinates avoids multiplying together large cancelling excited-state coefficients. No excitation-energy cutoff or overlap eigenvalue clipping is used.

A two-word number represents a sum of two binary64 values. The [product kernel](../src/cf/paired_math.cpp) splits rows into chunks for accurate batched dot products on Apple platforms and uses scalar two-word products elsewhere. Rounding errors and conditioning depend on the operation. Neither a fixed number of correct digits nor a bound on the model error follows from the storage size.

## Elimination and precision tests

Let $A(E)=H-(2E_d+E)N$ in MeV, with open coordinates $o$ followed by closed and compact coordinates $i$. The [solver](../src/cf/paired_reduction.py) factors the high word of $A_{ii}$ and uses two-word residuals to refine the columns $Y=\begin{bmatrix} I \\ X \end{bmatrix}$ with lower block $X=-A_{ii}^{-1}A_{io}$. For approximate columns with residual $R=(AY)_i$, the exact Schur form is

$$
S=Y^T A Y-R^T A_{ii}^{-1}R .
$$

The final term is quadratic in the residual. The procedure also applies to the overlap $N$ and shifted energy $A(-35)$. For those forms the interior factor must pass Cholesky. The resulting open Schur forms must **both** pass two-word Cholesky after exterior subtraction. The energy test screens deeply negative states relative to the chosen threshold. It provides no validation of the force.

The ten-width spin-two interior failed before any radius was chosen. [A witness calculation](../src/cf/paired_witness.py) takes the failed column, solves against its preceding factor and contracts the resulting vector with the original high and low overlap words. The [negative quadratic form](../results/paired/expanded/scattering/witness.csv) shows that a more accurate factorization of that same stored matrix alone cannot restore positivity. Binary64 geometry or angular input errors amplified by near dependence remain possible. We require nine or fewer complete widths in both spins.

For $z=(E-40\,\mathrm{eV})/(60\,\mathrm{eV})$ and $D=(60\,\mathrm{eV})N$ in consistent units, the linear term is $-Y^TDY$. Start with $V=(-DY)_i$ and solve $A_{ii}X=V$ at the center. The next pair of terms is $-V^TX$ and $-X^TD_{ii}X$. Update $V=D_{ii}X$ and repeat for three pairs through degree seven. Every inverse application uses residual corrections. [Checks](../results/paired/expanded/scattering/refinement.csv) report the relative size of the last correction before adding it, with an acceptance threshold of $2\times10^{-10}$, and a separate form correction for the stationary solves. [Direct endpoint checks](../src/cf/paired_checks.py) refactor the full interior at 0 and 100 eV independently of this expansion at three joins per spin. An independent small-system test compares all coefficients with a 70-digit full inverse.

## What changes when the join moves

The [open solver](../src/cf/paired_match.py) computes 50-digit Gaussian tails for kinetic, centrifugal, point-Coulomb and mass terms. It subtracts the direct exterior from the reduced forms, retaining two words. The microscopic exchange and rearrangement terms are still integrated over the full Gaussian domain. Their tails are assumed negligible beyond the join. For a different product join the subtraction and the edge values use each channel's own radius. Each test reuses the unchanged internal elimination.

For the corrected open pencil $S(z)$ and channel surface values $B$ the boundary Green matrix is $G=B^T S^{-1}B$. A [pivoted two-word solve](../src/cf/join.cpp) computes each coefficient by convolution. The [free test](free_join.md) compares a calculation with the microscopic couplings switched off to analytic regular waves. It tests radial resolution alone. For example, additional long lengths can improve that check while making the interacting overlap indefinite.

The [transport solver](surface_transport.md) propagates every channel from its own join to 40 fm using the appropriate free Coulomb or neutral equation, including the centrifugal term. Only the response at a common radius is used for crystal matching. We require positive partial currents over 41 energies from 0 to 100 eV and less than $10^{-7}$ relative change between degree five and degree seven. We also compare the primary transported series against pointwise solutions and move the exterior surface independently to 44, 48 and 52 fm.

The [case manifest](../results/paired/expanded/scattering/sequence.csv) reuses identical solutions across tests. `split_fm` is the entrance join and `product_start` is the exit join. In the joint scans the two are equal. In `entrance_*` and `exit_*` one is held fixed. In `screen.csv` the positive diagnostic is the smallest ratio of a Cholesky pivot to its original diagonal. A failed diagnostic instead gives the first failing pivot's value and its one-based index. A pass permits a rate calculation. It does not establish radius independence.

## Crystal inputs and limits

The [replay](extended_replay.md) reuses the electronic potentials, paths and drive trajectories. It recomputes the energy-dependent nuclear matching and all reaction currents. The [independent 50-digit check](precise_replay.md) uses the archived response coefficients and cached crystal inputs to recompute direct thermal and driven outputs, including coherence. Cross-checks of the readout can establish numerical consistency for these inputs only.

Binary64 inputs remain in force parameters, rotations, angular weights, Gaussian widths, normalization factors and the numerical coordinates chosen for preconditioning. The large factorizations and correction solves are binary64. The response is rounded for transport and storage. Electronic structure, vibrational time evolution, work and routine vectorized replay also use binary64. This is a mixed-precision calculation with independently checked stages. A fully arbitrary-precision calculation of the entire experiment would require regenerating the inputs as well.

## Reproduction

From an [installed checkout](../README.md#run-it), use a fresh output directory. The short route uses the archived nuclear responses.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=run/paired/expanded
mkdir -p "$out/scattering"
cp -R results/paired/expanded/scattering/. "$out/scattering/"
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache run/paired/exteriors --jobs 6 --verify --refine
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source run/paired --out run/paired --series expanded
python -m cf.precise_replay --source "$out" --cache run/paired/exteriors --jobs 6
python -m cf.paired_figure run/paired
```

To recalculate the nuclear integrals, replace the copy step with the following command. Use a C++17 compiler, tens of GiB of available RAM and a separate scratch directory with space for the large integral blocks. The archived run split work across independent processes and cached intermediate matrices. Worker counts and numerical libraries can change low words and pivot diagnostics.

```sh
python -m cf.paired_study --out "$out/scattering" --scratch run/paired/integrals --jobs 6
```

The focused tests cover primitive integrals, contraction, inverse moments, positivity, radial matching, transport, coherent event counts and the shipped results.

```sh
python -m pytest -q tests/test_paired*.py tests/test_cluster_ladder.py \
    tests/test_free_join.py tests/test_surface_transport.py tests/test_precise_replay.py
```
