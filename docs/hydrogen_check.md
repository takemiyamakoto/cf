# Testing the hydrogen pseudopotential at short separations

The crystal calculations bring two hydrogen nuclei closer together than in an ordinary chemical bond. The [hydrogen pseudopotential](https://pseudopotentials.quantum-espresso.org/upf_files/H.pbe-rrkjus_psl.1.0.0.UPF) smooths the electron–nucleus interaction near each site. Its generator lists an ultrasoft radius of 1 bohr (0.529 Å) for the H 1s state. When the two regions overlap, the accuracy of molecular energy differences merits a direct test.

We fixed the two nuclei of an isolated neutral molecule at each distance and solved for its two electrons independently in two representations. Deuterium and hydrogen have the same nuclear charge. The masses leave this fixed-nuclei electronic calculation unchanged. Both solvers used the spin-restricted PBE functional. The separate [molecular contact benchmark](molecule.md) tests the nuclear solver against a literature potential.

## Comparison

- [Quantum ESPRESSO](https://www.quantum-espresso.org/Doc/INPUT_PW.html) 7.6 used the same PSlibrary ultrasoft H potential as the crystal calculation, a 9 Å cubic cell, the Γ point, one doubly occupied orbital, 56 Ry wavefunction and 580 Ry density cutoffs, and an SCF target of 10⁻¹⁰ Ry. The [Martyna–Tuckerman treatment](https://doi.org/10.1063/1.477923) accounts for the electrostatic boundary of an isolated system. Finite-box effects can remain.
- [PySCF](https://pyscf.org/user/dft.html) 2.15.0 used all-electron restricted Kohn–Sham theory in free space. We uncontracted cc-pV5Z and added three tight s functions to each H for the electron density near each nucleus. The additional Gaussian exponents are 1608, 6432 and 25728 bohr⁻². We used 122 basis functions, integration grid level 5 and an SCF energy tolerance of 10⁻¹¹ hartree.

Each total energy includes bare internuclear repulsion. Let $r_*=1.50$ Å. Referencing each method to its own energy at $r_*$ removes any constant offset.

$$
D(r) = [E_{\rm AE}(r)-E_{\rm AE}(r_*)] - [E_{\rm PW}(r)-E_{\rm PW}(r_*)].
$$

Negative values mean the pseudopotential calculation placed the molecule higher in energy relative to that reference. The common $1/r$ nuclear term cancels. The [archived SCF results](../results/nonlinear/molecule/check.json) contain the individual total energies in hartree, the offsets in eV and solver diagnostics.

## Results

The molecular discrepancy at the shortest **crystal** point, 0.20 Å, was **−0.785 eV**. The molecular calculation also goes to 0.10 Å, where the discrepancy reaches **−1.989 eV**. All energies in the table are relative to 1.50 Å. The displayed digits are useful for replay and comparison.

| Separation (Å) | All-electron (eV) | Plane-wave (eV) | Difference (eV) |
| ---: | ---: | ---: | ---: |
| 0.10 | 96.66589 | 98.65454 | -1.98865 |
| 0.15 | 50.91059 | 52.19782 | -1.28723 |
| 0.20 | 29.32040 | 30.10552 | -0.78512 |
| 0.25 | 17.33944 | 17.81017 | -0.47072 |
| 0.35 | 5.46942 | 5.64693 | -0.17751 |
| 0.40 | 2.44015 | 2.54881 | -0.10866 |
| 0.50 | -0.91898 | -0.88498 | -0.03400 |
| 0.60 | -2.36331 | -2.35494 | -0.00837 |
| 0.75 | -2.91129 | -2.90931 | -0.00198 |
| 0.85 | -2.77058 | -2.76945 | -0.00113 |
| 1.10 | -1.79600 | -1.79540 | -0.00060 |
| 1.50 | 0.00000 | 0.00000 | +0.00000 |

## Numerical checks

We repeated the 0.10 Å and 0.20 Å points and the common reference at 1.50 Å under [four changes](../results/nonlinear/molecule/convergence.json). The table shows the absolute change in $D(r)$ in millielectronvolts (meV) for each test. These comparisons address numerical sensitivity within the isolated molecule.

| Change from reference calculation | At 0.10 Å (meV) | At 0.20 Å (meV) |
| --- | ---: | ---: |
| Uncontracted cc-pVQZ with three tight s functions | 9.5869 | 9.0353 |
| PySCF grid level 6 | 0.0050 | 0.0001 |
| 84 Ry wavefunction cutoff, same density cutoff | 5.8154 | 1.8858 |
| 10.5 Å cubic cell, same cutoffs | 0.4262 | 0.4405 |

All 18 plane-wave runs reported convergence. All 18 all-electron runs also converged. The largest estimated plane-wave SCF error was 4.01e-11 hartree. The local Quantum ESPRESSO build printed floating-point exception flags on exit. We verified the successful exit codes, finite XML energies, isolated-system nuclear repulsion, electron counts, cell geometry and SCF criteria. The independent cutoff and box tests help check sensitivity to these settings.

## Sensitivity model

For a sensitivity run, add $D(r)$ to the periodic potential. The interpolation uses shape-preserving cubic Hermite slopes at interior knots and zero slope at both ends. Below 0.10 Å the offset stays at its first value. From 1.50 Å outward it is zero. This construction preserves the bare Coulomb singularity and the original potential near the crystal's reference separation. It supplies no evidence about how the discrepancy behaves below 0.10 Å.

For PdD and PdD₀.₇₅ the finite periodic cell maps compression and extension onto inversion-related environments. The [pair solver](../src/cf/nonlinear.py) also applies the shift to the reflected separation on the extension side of those two potentials. Where that branch ends it continues the shift along its tangent.

The two calculations differ in basis, electrostatic boundary treatment and the representation of hydrogen. An isolated molecule lacks the metallic charge reservoir, neighboring ions, strain field and periodic array of displaced pairs. The molecular difference tests the effect of transferring a short-range energy discrepancy into the crystal. It cannot determine the true in-crystal correction or give a bound on it.

## Reproduction

Install the optional electronic dependencies and use the pseudopotential directory from the [electronic calculation](electronic.md). Only the H file is needed. The script validates its checksum. The `--convergence` option repeats selected points with varied settings.

```sh
python -m pip install -e '.[dft]'
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -m cf.hydrogen_check --work run/h2 --out run/molecule \
  --pseudo run/pseudo --pw pw.x --convergence
```

To evaluate the published sensitivity term using the base Python dependencies alone, run this example from the repository root.

```python
from cf.hydrogen_check import correction

shift = correction("results/nonlinear/molecule")
print(shift(0.20))       # eV
print(shift(0.20, 1))    # eV per Å
```
