# A periodic electronic calculation through coalescence

The question is how the energy changes when two deuterons in the same crystal are much closer than a chemical bond. The [previous calculation](nonlinear.md) stopped at 0.20 Å, where the two hydrogen pseudopotential regions already overlap. It continued the nonsingular part with a quadratic expression. Here [the electronic solver](../src/cf/inner_dft.py) evaluates that part directly for every distinct nearest pair in each strained cell. A [separate calculation in vacuum](united_atom.md) checks the molecular and helium limits. No molecular correction, fitted screening length or empirical electronic enhancement enters the new crystal potentials.

## What is calculated

Use the 13 [symmetry-distinct pairs](nonlinear.md#coordinates-and-electronic-calculation) in the same ten ordered cells at −2%, 0 and +2% isotropic linear strain. A displaced pair repeats once per conventional cell. For midpoint $M$ and unit bond direction $\hat e$, let $\delta=r\hat e/2$. The two unit charges lie at $M-\delta$ and $M+\delta$. The host and other D nuclei keep their positions. Each calculation relaxes the electrons throughout the periodic crystal, including the electrons on the metal. The approach is adiabatic and spin restricted. It assumes electronic equilibrium at each prescribed separation.

The active deuterons have bare Coulomb attractions and no pseudopotential. At $r=0$ they produce the electronic potential of a charge of $+2e$. There is one fixed orbital basis at the midpoint for the full path. No orbitals become redundant as the sources merge. The computational label `He` identifies the midpoint. It leaves the total number of electrons unchanged. At finite $r$ the one-electron operator replaces the central attraction with the sum of the two displaced attractions. The calculation does not convert fuel to helium or include the nuclear reaction energy in the electronic free energy.

The 17 separations in Å are

$$
0,\ 10^{-8},\ 10^{-5},\ 0.001,\ 0.010,\ 0.025,\ 0.050,\ 0.075,\ 0.100,\ 0.125,\ 0.150,\ 0.175,\ 0.200,\ 0.250,\ 0.300,\ 0.350,\ 0.400.
$$

The smallest positive point matches the starting radius of the [numerical contact calculation](pair.md). The computed values there and at zero agree within numerical precision. The extra decimal places in the archive permit a reproducible energy subtraction. They do not resolve changes in electronic energy smaller than the numerical uncertainty. The interval above 0.20 Å allows a second choice of join. The [replay guide](inner_replay.md) describes interpolation, comparison with the previous model and the nuclear assumptions.

## Avoiding cancellation

In atomic units, write the energy per periodic cell as

$$
F(r) = 1/r + f(r),\qquad f=F_\mathrm{el}+E_\mathrm{ion,reg}.
$$

The bare mutual repulsion diverges at zero separation. The finite $f$ includes electronic redistribution, attraction to nuclei and interactions of all ions with their environment. It depends on the reference convention. The nuclear calculation uses energy differences inside each electronic method and adds the mutual repulsion once.

**Direct space.** In the three-dimensional [Ewald sum](https://pyscf.org/_modules/pyscf/pbc/gto/cell.html#ewald), omit the two ordered terms for the chosen pair at zero lattice translation before dividing by any distances. Their net contribution after removal of $1/r$ is $-\operatorname{erf}(\eta r)/r$. Use $-2\eta/\sqrt{\pi}$ at zero. The remaining real-space, reciprocal-space, self and neutralizing-background terms retain their usual values. This also includes interactions with images of the pair. The endpoint reproduces the Ewald energy of a single charge of +2 at the midpoint. The tests compare finite separations with explicit ions, conventional Ewald energy and separate subtraction where that subtraction is well conditioned.

**Electronic attraction.** The perturbation relative to the united center has weights $+2,-1,-1$ at $M,M-\delta,M+\delta$ in the electron Hamiltonian. The net weight vanishes. The [range-separated integrals](https://pyscf.org/_modules/pyscf/pbc/df/rsdf_builder.html) use analytical short-range three-center matrix elements with [point-like sources](https://pyscf.org/_modules/pyscf/pbc/df/aft.html) represented in PySCF by exponent $10^{16}$ bohr⁻². For the reciprocal-space part the change in structure factor is

$$
e^{-i G\cdot M}\,[2-2\cos(G\cdot\delta)]
=4e^{-i G\cdot M}\sin^2(G\cdot\delta/2).
$$

This form avoids subtracting nearly equal cosines. The range split is numerical. The short and long parts sum to the Coulomb interaction. The implementation uses PySCF 2.15.0 internals to batch separations. The `native` control independently builds the operator using explicit sources, with a ghost at the midpoint carrying its basis functions.

## Electronic settings and self-consistency

- The electronic functional is PBE. Each periodic calculation uses one real Bloch point at Γ, including the cases with finer grids for the outer potential. The occupation width of 0.20 eV matches the outer calculation. It is a numerical approximation for metallic occupations and is distinct from the 300 K nuclear bath.
- The metal and spectator D sites use GTH-PBE pseudopotentials. Valence counts match the outer calculation, including semicore states. The metal basis uses the s, p and d contractions of GTH-DZVP-MOLOPT-SR, retaining primitives with exponents above 0.07 bohr⁻². Spectator D uses GTH-SZV-MOLOPT-SR. This is a mixed treatment with explicit point charges for the active pair.
- The midpoint basis has 11 s, 2 p and 5 d radial functions, each uncontracted. Their exponents form geometric sequences with ratio 3.35 and first exponents 0.20, 0.40 and 0.60 bohr⁻² respectively. The `basis` check adds two g shells with exponents 2 and 8 bohr⁻². A separate `radial` check adds 7 s, 4 p, 5 d and 3 f shells with first exponents 0.36, 0.73, 1.1 and 1.6 bohr⁻² and the same ratio of 3.35. A finite midpoint expansion smooths moving electron–nucleus cusps. The basis check and molecular calculation test the size of this error in different settings.
- The Coulomb matrix uses [periodic Gaussian density fitting](https://pyscf.org/user/pbc/df.html) with explicit even-tempered auxiliary bases in `setup`. The operator and density matrix are real at Γ. The code counts off-diagonal products twice when contracting triangular matrices. The reciprocal mesh of the range split is separate from the Bloch sampling of crystal momentum.
- PBE uses [periodic atom-centered Becke quadrature](https://pyscf.org/user/pbc/dft-settings.html). The radial and angular counts are 36 × 194 for metals, 24 × 110 for spectator D and 60 × 302 at the midpoint. The `grid` check raises these to 50 × 302, 34 × 194 and 78 × 434. The electron count from the orbital occupations and the integral of the density on this quadrature are recorded separately. Their difference measures integration error.
- At every iteration the solver diagonalizes the Hamiltonian in an orthonormalized basis and solves for the chemical potential at fixed electron count. Occupations range from 0 to 2. This also permits an odd total electron count in PdD₀.₇₅ with equal average spin occupations. Recompute the Hartree and exchange-correlation fields and mix them using the last ten field residuals. The convergence condition is a Frobenius norm below $3\times10^{-7}$ hartree for the residual in the orthonormal basis. An unconverged calculation raises an error. The previous point initializes the field, without constraining the final density.
- The free energy uses the one-body expectation, half the density–Hartree contraction, the PBE exchange-correlation energy, the regularized Ewald energy and minus the occupation width times the dimensionless Fermi entropy. All components are in the [periodic archives](../results/inner/periodic). The [replay](../src/cf/inner.py) checks the sum, electron count, convergence and geometry identifiers.

## What the checks can establish

The [numerical checks](../results/inner/checks) measure changes in $f(r)-f(0)$ or in the same curve referenced at 0.20 Å. They use unstrained cells. The `grid`, `basis` and `radial` checks cover TiD₂ and PdD₀.₇₅ at nine separations. The `reverse` check starts from a fresh solution at 0.20 Å and moves inward through nine withheld radii to zero. The `corner` check replaces Γ in PdD with the single reduced wave vector (½, ½, ½) and evaluates the three one-electron operators separately. The `native` comparison for PdD₀.₇₅ at 0.20 Å uses PySCF's full nuclear attraction and PBE integration routines and unpacks the density fitting tensor. It checks the operators at the converged state.

Several exploratory extensions using tighter g shells triggered singular-value diagnostics in the libcint integration library. We excluded those runs from the archive and the nuclear calculation. The primary runs and the two published basis checks did not print those diagnostics. The checks probe sensitivity to selected changes in the basis. They leave uncertainty about tightly localized orbitals.

Changing between two individual Bloch points cannot establish convergence across the Brillouin zone. The checks also leave finite-size effects, electronic functional error, spectator pseudopotentials and the fixed lattice approximation. The inner and outer solvers have different cores and electronic sampling. Matching their energy at 0.20 Å generally leaves a slope discontinuity. The results include alternative slope and matching-radius choices. None of these approximations models the strong interaction between nuclei. The zero-range nuclear reaction coefficient and point-charge continuation to numerical contact remain separate physical assumptions.

## Reproduction

Use Python 3.12 and the `dft` extra from the repository root. The electronic pass is compute intensive. Each geometry is independent. The second command prints the exact names that `--name` accepts for a single path.

```sh
python -m pip install -e '.[dft]'
python -m cf.inner_dft --list --out run/inner
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.inner_dft --out run/inner --jobs 2
for mode in grid basis radial reverse corner native
do
    python -m cf.inner_dft --mode "$mode" --out run/inner --jobs 2
done
python -m cf.united_atom --out run/inner/molecule
python -m cf.inner --source run/inner --outer results/nonlinear --out run/inner --verify --refine --jobs 2
python -m cf.inner_checks --source run/inner --out run/inner
python -m cf.inner_figure --source run/inner --out run/inner
```

The [archived curves](../results/inner/README.md) allow the nuclear replay without PySCF or Quantum ESPRESSO. Rebuilding the previous outer potentials separately requires the [outer electronic workflow](nonlinear.md#reproduction).
