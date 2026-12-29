# Nested extensions of the bound clusters

The [extension solver](../src/cf/intrinsic_extension.py) starts from the [seven-scale deuteron and 5 × 5 trimer grid](intrinsic.md#compact-widths). The earlier compact grids were optimized separately. In this scan, every old primitive survives the next increase. The interaction, regulators and three-body strength stay fixed. We chose the added scales from the coverage of the isolated coordinates, without consulting any crystal or fusion rate.

## Choice of scales

Lengths are in fm on the mass-scaled Jacobi coordinates. For the deuteron the physical separation is $\sqrt{2}$ times its Jacobi radius. The same trimer pair $(b,c)$ is used for triton and helium-3. Its diagonal Gaussian is $\exp[-(x^2/b^2+y^2/c^2)/2]$, where $x$ describes the pair and $y$ the third nucleon relative to the pair.

| Step | Added deuteron scale | Added trimer pair | Purpose |
| ---: | ---: | ---: | --- |
| 1 | 0.45 | (0.47, 1.70) | Resolve shorter pair distances than the previous minima of 0.67 and 0.64, keeping the third nucleon near a middle scale. |
| 2 | 10.70 | (1.45, 6.20) | Extend the deuteron and spectator tails by about a factor 1.44. Retain a compact pair for the diffuse spectator. |
| 3 | 1.80 | (4.50, 2.20) | Fill the deuteron gap between 1.44 and 2.21. Extend the trimer pair past 2.93 with an intermediate spectator scale. |

The deuteron adds one S and one D primitive per step. A trimer adds one spatial pair, with two S spin couplings and two D axes. The number of spatial pairs is $25+k$. The original rows remain in their original relative order within each S or D block. The ground-state coefficients and all [breakup pseudostates](continuum.md) are solved anew in each space. The primitive bases are nested, while the eigenvectors generally change.

## Isolated results

The table gives positive binding energies in MeV and the lowest added closed threshold relative to two ground-state deuterons. Here the first deuteron pseudostate determines that threshold, $E_{d^*}-E_d$.

| Step | Rank of d | Rank of each trimer | d | Triton | Helium-3 | First closed threshold |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 14 | 100 | 2.224201375 | 8.514625578 | 7.786223795 | 2.851612960 |
| 1 | 16 | 104 | 2.224414733 | 8.515010729 | 7.786662532 | 2.851192589 |
| 2 | 18 | 108 | 2.224415372 | 8.515015265 | 7.786664257 | 2.481596453 |
| 3 | 20 | 112 | 2.224444021 | 8.515027889 | 7.786677664 | 2.479187403 |

All three states retained every direction above the $10^{-11}$ relative metric cutoff, with rank equal to the full primitive count at every step. The diffuse extension changed the deuteron binding by less than 1 eV but lowered the first discrete breakup threshold by about 370 keV. This sensitivity matters even when a bound-state energy looks stable. The last threshold still lies about 255 keV above the one-deuteron breakup onset of this model. The [larger isolated calculations](../results/resolved/intrinsic/convergence.csv) also bind each trimer by about 15 keV more. These tests assess a finite enlargement and cannot establish convergence of the full continuum or of reaction rates.

## Reproduction

After [installation](../README.md#run-it), a C++17 compiler is needed for the trimer matrix elements.

```python
from cf.intrinsic_extension import extension

for k in range(4):
    fit, states, spectra = extension(k, jobs=1)
    print(
        k,
        [s.rank for s in states],
        [-s.energy for s in states],
        spectra[0].energies[1] - states[0].energy,
    )
```

Run `python -m pytest -q tests/test_intrinsic_extension.py` to check the primitive ordering in both scattering sectors, compare with a subset of a larger rectangular grid, and verify the generalized eigenvalues independently from submatrices of the largest calculation. The tests also check orthogonality in the antisymmetric metric and variational interlacing at each increase.
