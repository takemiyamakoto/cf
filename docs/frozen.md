# Frozen phonon in ideal cubic TiD₂

One test of the [catalog](crystals.md) is to calculate a vibrational energy
directly from periodic electronic structure. The catalog's TiD₂ value of
100.45 meV comes from a TiH₂ vibrational measurement and harmonic isotope
scaling. This check samples **one zone-centre optical displacement**. A
spectrum averaged over wave vectors can peak elsewhere. The check leaves
the pair model's input parameters unchanged.

## Reproduction

From a checkout with Python 3.11 or newer, install the optional electronic
structure backend and run

```sh
python -m pip install -e '.[dft]'
cf frozen --k-grid 2 --cutoff-ha 85 --step-a 0.04 --multigrid --out run/phonon
```

The command writes a `point-N.json` file per converged calculation and a
`phonon.json` report with the input records, curvature estimates, mode mass,
squared angular frequency and quantum. Add `--richardson` for a third point at
twice the displacement. Each electronic calculation can take substantially
longer than solving the radial nuclear model.

## Cell and electronic energy

The primitive translation vectors are $a/2$ times $(0,1,1)$, $(1,0,1)$ and
$(1,1,0)$. The cell volume is $a^3/4$. Ti remains fixed at the origin.
In Cartesian coordinates the D sites are

$$
(a/4+u,a/4,a/4),\qquad (3a/4-u,3a/4,3a/4).
$$

All cells repeat this same pattern. The electronic problem uses H sites
because the nuclear charge is identical for both isotopes. The mass enters
when converting the curvature to a frequency.

[PySCF's periodic Kohn–Sham implementation](https://pyscf.org/user/pbc/scf.html)
uses spin-restricted PBE here, with the GTH-PBE pseudopotential,
GTH-DZVP-MOLOPT-SR Gaussian basis and a Γ-centred electronic $k$-point mesh.
The cutoff in hartree controls the auxiliary grid. The optional
[multigrid integration scheme](https://pyscf.org/user/pbc/dft-settings.html)
changes how the Coulomb and exchange-correlation terms are evaluated.
We difference the electronic free energy $F$ per primitive cell at fixed
Fermi–Dirac smearing. The default 0.2 eV smearing assists electronic
convergence and differs from the ionic temperature used for the pair
simulation. Both the internal energy and the free energy are recorded.
Each self-consistent calculation must converge before its result is saved.

## From displacement to quantum

Reflection in the plane $y=0$ exchanges the two sublattices up to fcc
translations and reverses the sign of the displacement parameter. Thus
$F(u)=F(-u)$ for this ideal structure. With the step $h$ in Å, the
central difference and its optional Richardson extrapolation are

$$
K_h=\frac{2[F(h)-F(0)]}{h^2},\qquad
K_{\mathrm{R}}=\frac{4 K_h-K_{2h}}{3}.
$$

The latter cancels the contribution of a quartic term in $F$. Both
estimates assume smooth energies. Since two atoms each move by $|u|$,
the kinetic energy per cell is $2m_{\mathrm D}\dot u^2/2$. The effective
mass of this coordinate is twice the
[neutral deuterium mass](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H).
The D–D relative displacement on the corresponding axial bond is $2u$.

$$
\omega^2=\frac{K}{2m_{\mathrm D}}, \qquad q=\hbar\omega.
$$

Convert $K$ from eV/Å² to N/m and the mass to kg before evaluating the
frequency. For a curvature of 1 eV/Å² the quantum is about 32.21 meV.
The report retains the signed `omega_squared_s2`. If $K\le 0$, `quantum_mev`
is null. A negative curvature indicates an instability in the chosen
direction or numerical error and calls for a convergence study.

## Limits

The small electronic mesh and modest cutoff are pilot settings. Vary the
mesh, cutoff, integration scheme, electronic smearing and displacement
independently, monitoring **changes in curvature**. Reducing $h$ increases
the effect of energy errors as $1/h^2$. A converged electronic iteration
alone does not settle this issue. Also check the basis and pseudopotential
before assigning a quantitative uncertainty.

This local stiffness at a fixed lattice constant does not establish phase
stability, an optical lifetime, the energy cost of driving a mode, or the
electronic barrier at nuclear separations. Determining those would require
separate calculations. The [analytic tests](../tests/test_frozen.py)
exercise the geometry, curvature, units and rejection of mixed settings
without running PySCF.

## Pilot result and sensitivity of the pair model

The [two converged electronic calculations](../results/reference/phonon/phonon.json)
used PySCF 2.15.0, multigrid integration, a 2 × 2 × 2 electronic mesh and a
27 × 27 × 27 real-space grid. At a displacement of 0.04 Å the free energy
increased by 8.442 meV per primitive cell. This gives a curvature of
10.55 eV/Å² and a vibrational quantum of **104.65 meV**. That is about 4.2%
above the catalog proxy. These two numbers probe different vibrational
observables. This run has no independent cutoff or mesh convergence estimate.

For an illustration of the sensitivity, the [additional pair trajectory](../results/reference/phonon/trace/trace.json)
inserts that quantum into the cubic cell's single-coordinate model. It uses
zero strain, 300 K, 0.20 Å screening and 180° phase. At the same dimensionless
drive and pulse count, the carrier frequency and window adjust to the new
spacing. The log₁₀ gain moves from −96.41 to −98.11, a decrease by a factor of
about 50. Neither rate is a first-principles D–D fusion prediction. The main
grid retains the original optical estimate.

After running the frozen calculation above, reproduce this comparison with

```sh
quantum=$(python -c 'import json; print(json.load(open("run/phonon/phonon.json"))["quantum_mev"])')
cf trace --material TiD2 --screening-a 0.2 --phase-deg 180 --steps-per-cycle 40 \
  --quantum-mev "$quantum" --out run/phonon/trace
```
