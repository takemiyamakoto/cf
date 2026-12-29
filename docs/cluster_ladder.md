# Higher-precision isolated clusters

The [cluster solver](../src/cf/cluster_ladder.py) recalculates the deuteron, triton and helium-3 ground states and the entire finite S and D excitation spectrum of each. It extends the [earlier nested grids](intrinsic_extension.md). The choice of widths uses coverage of the internal coordinates and independence of the basis. The crystal reaction rates play no part in that choice.

## Additional primitive functions

All lengths are in fm on the mass-scaled Jacobi coordinates of the [intrinsic calculation](intrinsic.md). A deuteron length $b$ adds both S and D waves with physical radial dependence $r^{\ell+1}\exp[-r^2/(4b^2)]$. A trimer pair $(b,c)$ adds two S spin couplings and two D axes on $\exp[-(x^2/b^2+y^2/c^2)/2]$ for each charge. The first coordinate refers to a pair and the second to the third particle relative to that pair.

| Step | Added deuteron length | Added trimer pair | Coverage |
| ---: | ---: | ---: | --- |
| 4 | 1.15 | (1.45, 0.47) | Fill the gap between 0.94 and 1.44 and resolve a shorter second trimer coordinate. |
| 5 | 15.40 | (3.60, 5.30) | Resolve the deuteron tail and a diffuse configuration in both trimer coordinates. |
| 6 | 0.31 | (0.47, 3.60) | Extend the shortest deuteron scale and combine a compact trimer pair with a diffuse spectator. |
| 7 | unchanged | (2.30, 1.38) | Fill intermediate gaps in both trimer coordinates. |
| 8 | unchanged | (0.70, 6.20) | Add a short trimer pair with a long second coordinate. |
| 9 | unchanged | (4.40, 0.90) | Add a diffuse trimer pair with a short second coordinate. |

The primitive spaces are nested. Each larger calculation redetermines every eigenvector, including the ground state. Steps 7–9 isolate changes to the trimer space at fixed deuteron grid. Stability along these three steps alone says nothing about convergence of the two-body continuum.

## Matrix elements and eigensystems

The deuteron integrals use a local 50-decimal-digit context for the analytic Gaussian moments, kinetic terms, tensor and central forces. The trimer calculation uses the [two-word spatial kernel](../src/cf/solid.cpp) with a noninteracting spin-1/2 spectator. We retain only permutations fixing the spectator and multiply their weights by four to recover the three-body antisymmetrizer. The interaction includes only pairs and the triple of active nucleons. The unit-normalized spectator factor contributes $3(\hbar^2/2m_N)/4$ to the kinetic energy in the chosen coordinates and widths. We subtract that constant times the overlap before diagonalizing. The trimer and deuteron norm and Hamiltonian entries each retain two binary64 words.

For an eigenvector matrix $C$ of $HC=NC\Lambda$, compute

$$
G=C^TNC,\quad A=C^THC,\quad
\lambda_j=A_{jj}/G_{jj},\quad
R_{ij}=A_{ij}-G_{ij}\lambda_j.
$$

The initial vectors come from a binary64 symmetric generalized eigensolve. Two correction sweeps update $C$ to $C+CQ$, where $Q_{ij}=R_{ij}/(\lambda_j-\lambda_i)$ for distinct indices and $Q_{jj}=(1-G_{jj})/2$. This is the linearized eigenvector and normalization correction in the current basis. We evaluate projections, residuals, Rayleigh quotients and accumulated vectors in two words. The small corrections use binary64 gaps and quotients, with a fresh two-word residual at each sweep. The solver rejects a norm eigenvalue ratio at or below $10^{-11}$ and a consecutive energy gap below $10^{-10}$ MeV. No state was removed.

Across all ten grids in the isolated calculation, the smallest ratio of minimum to maximum norm eigenvalues was $3.42 \times 10^{-8}$. The largest metric error was $2.25 \times 10^{-25}$ or less and the largest projected residual element was below $1.44 \times 10^{-24}$ MeV, measured from both words of the exported spectra.

The output of `extended(k, jobs)` supplies a high word for each energy and coefficient and a separate low word for use in subsequent contractions. The ordinary `ladder(k, jobs)` interface returns the high words alone. Its reported norm and residual diagnostics refer to those rounded eigenpairs. The solver additionally checks the full two-word pairs, requiring $\max |G-I|<10^{-20}$ and $\max |R|<10^{-16}$ MeV. These are errors for the chosen discrete matrices. Inputs including the fitted force, widths, Jacobi transformations, angular weights and spatial scale factors are binary64. This refinement cannot address force uncertainty, incomplete continuum channels or errors in those inputs.

## Isolated results

Positive binding energies and the lowest discrete closed-channel excitation threshold, in MeV. Ranks include the ground state. The threshold here is $E_{d^*}-E_d$.

| Step | Deuteron rank | Each trimer rank | Deuteron | Triton | Helium-3 | Threshold |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 20 | 112 | 2.224444021 | 8.515027889 | 7.786677664 | 2.479187403 |
| 4 | 22 | 116 | 2.224511196 | 8.515268876 | 7.786918740 | 2.478380968 |
| 5 | 24 | 120 | 2.224511255 | 8.515272568 | 7.786927702 | 2.336418061 |
| 6 | 26 | 124 | 2.224525975 | 8.515281716 | 7.786938537 | 2.336425975 |
| 7 | 26 | 128 | 2.224525975 | 8.515331734 | 7.786987126 | 2.336425975 |
| 8 | 26 | 132 | 2.224525975 | 8.515357562 | 7.787017207 | 2.336425975 |
| 9 | 26 | 136 | 2.224525975 | 8.515359557 | 7.787019044 | 2.336425975 |

Adding the longest deuteron scale at step 5 changed the deuteron binding by about 0.059 eV and lowered the first discrete threshold by about 142 keV. At step 6 the first discrete level still lies about 112 keV above the one-deuteron breakup onset of this model. Stable binding energies alone cannot establish scattering convergence.

## Reproduction

After [installation](../README.md#run-it) with a C++17 compiler, the following script reproduces the isolated results.

```python
from cf.cluster_ladder import extended

for k in range(3, 10):
    (_, states, levels), low = extended(k, jobs=2)
    print(k, [s.rank for s in states], [-s.energy for s in states],
          levels[0].energies[1] - levels[0].energies[0])
```

The [tests](../tests/test_cluster_ladder.py) check primitive ordering, retained ranks, eigenvalue interlacing and excitation thresholds. They compare deuteron matrix elements with direct radial quadrature, trimer blocks with the independent kernels of the earlier calculation, and a sensitive generalized eigenproblem with analytic eigenpairs. Run `python -m pytest -q tests/test_cluster_ladder.py`.
