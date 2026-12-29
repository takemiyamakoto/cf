# Isolated D–D electronic energy through coalescence

What should a short-range electronic solver return for two unit charges in vacuum? At zero separation the attraction becomes that of a single charge of +2. The two-electron ground state then has the electronic Hamiltonian of neutral helium. The repulsion between point nuclei still diverges. This test concerns only the finite electronic term.

We solved for the electrons at 17 separations, including zero, with both a basic and an extended basis. The extended calculation lowers the electronic energy by **7.20477 eV** from 0.20 Å to coalescence. Near zero the change becomes much smaller. In the same calculation the energy increases by just 0.000374 eV from zero to 0.001 Å. These are vacuum values. A crystal can exchange charge with the pair and change the density near it. The vacuum solution alone cannot identify the electronic potential in a metal.

## Results

The [archive](../results/inner/molecule/check.json) gives absolute electronic energies in hartree, electronic derivatives in eV/Å, midpoint number densities in electrons per cubic bohr, basis settings and convergence diagnostics. The table uses the extended basis. The last column gives the signed difference between the extended and basic calculations.

| D–D separation (Å) | Electronic change from zero (eV) | Electronic slope (eV/Å) | Extended minus basic (meV) |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | −0.00155 |
| 0.00001 | 0.0000000375 | 0.007497 | −0.00154 |
| 0.001 | 0.00037389 | 0.74655 | −0.00155 |
| 0.010 | 0.03609945 | 7.07679 | −0.02729 |
| 0.025 | 0.21273971 | 16.18696 | −0.03216 |
| 0.050 | 0.77170881 | 27.86689 | −0.05759 |
| 0.075 | 1.57672207 | 36.02889 | −0.13173 |
| 0.100 | 2.55107732 | 41.55019 | −0.30246 |
| 0.125 | 3.63756950 | 45.10591 | −0.47085 |
| 0.150 | 4.79451121 | 47.22989 | −0.79635 |
| 0.175 | 5.99068358 | 48.33369 | −1.13929 |
| 0.200 | 7.20476717 | 48.67039 | −1.11749 |
| 0.400 | 16.33192183 | 40.98776 | −4.81230 |
| 0.600 | 23.53568892 | 31.33653 | −13.04215 |

An exploratory calculation with $\ell=12$ raised quadrature warnings in the off-center integral library. We excluded that trial from the comparison and used the settings shown below. The last two points check the overlap with calculations at larger separations. A midpoint expansion resolves the two separate nuclear cusps progressively less well as the distance increases. Differences between the two numerical settings measure sensitivity and cannot bound errors in the exchange-correlation functional.

## Electronic calculation

The [solver](../src/cf/united_atom.py) uses spin-restricted, all-electron PBE. In atomic units the one-electron operator at separation $R$ is

$$
h(R)=-\tfrac12\nabla^2-\frac1{|\mathbf x-R\hat z/2|}-\frac1{|\mathbf x+R\hat z/2|}.
$$

[PySCF](https://pyscf.org/pyscf_api_docs/pyscf.gto.html#pyscf.gto.mole.Mole.with_rinv_origin) computes the two off-center attraction matrices with point charges at $\pm R/2$. The molecular object supplies a single basis center. The expansion and quadrature grid remain fixed as the charges move. This avoids nearly linearly dependent functions on approaching centers. Omitting internuclear repulsion from the outset also avoids subtracting a divergent term from a total energy. Neither an extrapolation nor a finite nuclear-size correction enters this vacuum calculation.

For the doubly occupied, inversion-even orbital $\phi$, each normalized basis function is proportional to $r^\ell \exp(-\alpha r^2)Y_{\ell 0}(\theta)$. Only even $\ell$ enter the axial expansion. The exponents start at 0.045 bohr⁻² for s functions and $0.07\ell$ bohr⁻² for higher angular momenta. Successive exponents have a common ratio up to an exclusive cutoff of $3\times10^6$ bohr⁻² for s functions or the angular cutoff in the table for higher shells.

| Setting | Maximum $\ell$ | Ratio | Angular cutoff (bohr⁻²) | Axial functions | Grid |
| --- | ---: | ---: | ---: | ---: | ---: |
| Basic | 8 | 2.2 | 5,000 | 74 | 330 × 52 |
| Extended | 10 | 1.9 | 11,000 | 112 | 390 × 68 |

Gauss–Legendre quadrature covers $-18\le\ln(r/\mathrm{bohr})\le4$ and $-1\le\cos\theta\le1$. Azimuthal integration is exact by symmetry. [Libxc through PySCF](https://pyscf.org/pyscf_api_docs/pyscf.dft.html#pyscf.dft.libxc.eval_xc) supplies the PBE energy and derivatives. The two nonzero components of the number-density gradient are radial and polar in the local orthonormal frame. The functional depends on their squared length. The matrix derivative includes the gradient of each basis-function product.

For the Hartree energy the solver expands the density $n=2\phi^2$ through angular degree $2\ell_{\max}$. Each Gaussian product has radial part $r^q e^{-s r^2}$. Its degree-$L$ potential uses the radial integral

$$
r^{-L-1}\int_0^r x^{q+L+2}e^{-s x^2}\,dx+
r^L\int_r^\infty x^{q-L+1}e^{-s x^2}\,dx,
$$

evaluated with lower and upper incomplete gamma functions. The angular integral of three harmonics and $4\pi/(2L+1)$ supply the remaining factors. The solver independently initializes each point from the lowest eigenvector of $h$. Each iteration mixes 70% of the newly solved orbital with 30% of the previous one, after aligning their signs, then normalizes. Acceptance requires an energy change below $10^{-12}$ hartree, an unmixed orbital update of norm below $10^{-8}$ and two integrated electrons within $10^{-9}$.

Because the basis does not move with the charges, the electronic slope follows directly from the attraction derivative. For a real orbital it equals $-4\int (\partial_z\phi)\,\phi\,|\mathbf x-R\hat z/2|^{-1}\,d^3x$ in atomic units. The two centers have equal and opposite gradients. Their two displacement factors of $\pm1/2$ give the single-center expression above.

## Independent checks

- A conventional PySCF helium calculation at zero separation gave −2.8929348661 hartree, within $1.76\times10^{-7}$ eV of the extended two-center attraction result. It used 36 s primitives with exponents $0.03\times1.75^i$ for $i=0,\ldots,35$, a level-7 integration grid and a $10^{-12}$ hartree convergence threshold.
- At 0.20 Å a separate test with $\ell\le2$ compared the axial solver against conventional PySCF with all magnetic sublevels, its own Coulomb solver and a level-7 grid. The two methods differed by $6.10\times10^{-8}$ eV using the same exponents. This checks the algorithm within the small basis.
- For the [earlier two-center all-electron calculation](hydrogen_check.md), subtracting the known point repulsion at 0.10, 0.15 and 0.20 Å gives electronic energies within 2.07 meV of the extended midpoint calculation. The discrepancy reaches 14.8 meV at 0.60 Å.
- At coalescence the spherical electron density implies $E_{\rm el}''(0)=2\pi n(0)/3$ in atomic units. To obtain this coefficient, integrate the change in attraction over the spherical density inside $r<R/2$. Exterior shells contribute no first-order energy change and the electron-density response enters at higher order. The computed origin density predicts 749.69344 eV/Å². The analytic energy derivative divided by separation at $10^{-8}$ Å agrees to seven significant figures within this basis. The electronic energy difference itself at that distance is below useful double precision.

## Reproduction

With the optional electronic dependencies installed, run the following from the repository root.

```sh
python -m pip install -e '.[dft,dev]'
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -m cf.united_atom --out run/vacuum
python -m pytest -q tests/test_united_atom.py
```

The tests check the published archive, analytic Gaussian potentials and multipole quadrature. With PySCF installed they also check the zero-distance Hamiltonian and compare the analytic derivative against a fresh centered finite difference at 0.20 Å.
