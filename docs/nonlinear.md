# Pair approach with self-consistent electrons

The [earlier calculation](electronic.md) derived a static screening length from the density of electronic states near the Fermi level. The calculation here recomputes the electronic ground state at each displacement, allowing nonlinear changes throughout the cell. It uses the resulting free energies and ionic forces to construct the potential in the nuclear equation. No screening length, Yukawa core or optical spring is added.

The question is whether two bound deuterons could fuse often enough to supply the energy of their vibrational drive. This is different from irradiating the target with accelerated ions in the [2025 beam experiment](beam.md).

## Coordinates and electronic calculation

The [path generator](../src/cf/approach.py) uses the [same ten ordered crystal models](crystals.md) and their conventional periodic cells. For each linear strain of −2%, 0 or +2%, space-group operations partition the nearest D–D bonds into symmetry orbits. The algorithm tracks both the midpoint modulo a lattice translation and the displacement up to sign, including bonds across cell boundaries. Each orbit has a representative within one cell. Only the two chosen D sites move, symmetrically along their original axis. The cell, midpoint, other D atoms and metal sites remain fixed while the valence and semicore electrons relax self-consistently. One displaced pair repeats in every cell. The [cell size check](size_check.md) tests how much that constraint can matter.

| Ordered cell | Pair indices and numbers of equivalent bonds per conventional cell |
| --- | --- |
| PdD | 4–5 × 24 |
| PdD₀.₇₅ | 4–5 × 12 |
| TiD₂, cubic | 4–5 × 24 |
| TiD₂, tetragonal | 4–5 × 8 |
| ZrD₂ | 4–5 × 8 |
| ZrD₁.₅ | 4–6 × 12 |
| YD₂ | 4–5 × 24 |
| TiD₁.₅, order 1 | 4–5 × 4, 4–8 × 8, 8–9 × 2 |
| TiD₁.₅, order 2 | 4–7 × 4, 6–7 × 8 |
| TiD₁.₅, order 3 | 4–6 × 12 |

Indices start at zero. An orbit's multiplicity counts alternative pairs. It does not multiply the gain because activating additional independent pairs also costs work. No amplitudes are added between different bonds.

Each path starts at the original site distance $d$. Follow the same pair of image sites even when another periodic image becomes closer. Sample $d-0.14$, $d-0.36$, intermediate radii with spacing up to 0.38 Å down to 1.50 Å, and 1.10, 0.85, 0.60, 0.40 and 0.20 Å. Two additional points at $d+0.14$ and $d+0.36$ probe extension. The original sites need not minimize energy on a given mesh.

[Quantum ESPRESSO 7.6](https://www.quantum-espresso.org/Doc/INPUT_PW.html) uses the [same PBE functional, PSlibrary ultrasoft pseudopotentials and 56/580 Ry cutoffs](electronic.md) as the earlier static study. The reference mesh here is a half-step shifted 2 × 2 × 2 Monkhorst–Pack grid in each conventional cell. The small-displacement energy in PdD changed sign under mesh refinement. We therefore repeated PdD and PdD₀.₇₅ at all three strains on a 4 × 4 × 4 shifted grid. The Fermi–Dirac width is 0.20 eV, a numerical approximation for metallic occupations. It is much larger than the thermal energy in the 300 K nuclear bath. The fitted potential is the electronic free energy $F=E-TS$ at that smearing, including ion repulsion. The ionic forces are derivatives at the same smearing. Each displacement starts a fresh self-consistent solution with a target of $10^{-7}$ Ry. Electrons are spin paired in the sense of equal spin channels with fractional occupations. Lattice relaxation, magnetic ordering and nonadiabatic dynamics are outside the calculation.

The [charge analysis](redistribution.md) reconstructs the number density and removes the shifted reference atomic densities. It reports how the displaced bonding density differs from a finite-difference linear extrapolation, integrated over the cell and over a sphere of radius 0.50 Å centered between the nuclei. These fields help interpret the energy curve. They supply no additional multiplier on the reaction rate. The archived XML, positions, electron counts, force sums, energy differences and convergence checks are available for inspection.

All 534 local Quantum ESPRESSO runs printed the same floating-point flags after `JOB DONE` (invalid operation, division by zero, overflow and underflow). The [molecule controls](hydrogen_check.md) also showed flags. All 534 jobs exited successfully and reported electronic convergence. The archived energies, forces and charge data are finite. The raw XML was checked against the derived energy differences and force projections, and an independent postprocessor checked a subset of the densities. These checks do not establish the cause of the flags or exclude systematic numerical error.

## From fixed-nuclei energies to contact

Let $\hat e$ point from site $i$ to $j$. Given their midpoint $M$, place them at $M\mp r\hat e/2$. The force on an ion is the negative free energy gradient. Thus

$$
V(r)=F(r)-F(d),\qquad V'(r)=\tfrac12(\mathbf F_i-\mathbf F_j)\cdot\hat e .
$$

The [surface code](../src/cf/nonlinear.py) removes the exact point-charge term $C/r$, with $C=e^2/(4\pi\epsilon_0)$, before interpolation. The finite part $W=V-C/r$ has slope $W'=V'+C/r^2$. A piecewise cubic Hermite interpolant matches both values and slopes. Below the smallest retained radius $a$ the default continuation is

$$
V(r)=C/r+W(a)+\frac{aW'(a)}{2}\left[(r/a)^2-1\right].
$$

It matches the energy and force at $a$ and gives zero derivative of the finite part at coalescence. No electronic calculation was performed at nuclear contact. At these distances the hydrogen pseudopotentials overlap and their transferability is uncertain. The [molecular comparison](hydrogen_check.md) directly tests part of this problem.

On the extension side, the continuation is a quadratic with the last value and slope and the curvature estimated by the last two slopes. In PdD and PdD₀.₇₅ inversion about a site maps $d+u$ onto $d-u$ in these cells. The code checks both independently computed extensions and averages the matching energy and antisymmetric force. It reflects the compression branch up to $2d-1.10$ Å, then uses a quadratic wall. This symmetry is a feature of the small periodic environment. It need not hold for an isolated pair in a large crystal.

| Variant | Change to the central calculation |
| --- | --- |
| `direct` | Use every knot and join at $a=0.20$ Å. |
| `molecule` | Add the distance-dependent discrepancy between isolated all-electron and pseudopotential PBE calculations relative to 1.50 Å. |
| `early_join` | Omit the 0.20 and 0.40 Å samples and start the quadratic continuation at 0.60 Å. |
| `quartic` | Replace the power 2 and divisor 2 of the finite part by 4, preserving the match at 0.20 Å. |
| `soft`, `stiff` | Halve or double the curvature of the outer wall, with fixed value and slope at the join. |

The [radial solver](pair.md) uses reduced mass $m_d/2$ and 40 eigenstates on a 0.003 Å mesh. A 25 meV scale sets the numerical domain and initial grid only. The new Hamiltonian sets the level spacings, wavefunctions and tunneling amplitudes. The numerical domain scale does not impose a physical minimum gap on a double well. The solver checks a 10⁻⁵ eV minimum separation between levels against an absolute residual limit of 10⁻⁸ eV, and checks the orthogonality of the reconstructed eigenvectors. The origin uses a regular Coulomb solution matched in the forbidden region. This retains the earlier normalization of the nuclear contact rate. The directional energy curve is mapped onto a single radial coordinate with an s-wave contact prescription. It omits transverse confinement, collective phonon dynamics, electron dissipation during tunneling and changes in the nuclear reaction channels.

The [two-pulse simulation](dynamics.md) keeps the pulse envelope, phase choices (0°, 90°, 180°, 270°), bath and drive protocol. Each carrier is tuned to its own first transition, with the peak force scaled so that its adjacent-level coupling is 4% of the gap. A change in the potential also changes the frequency, delivered work and duration. Only adjacent vibrational transitions are driven. Each run includes a 300 K bath, at least 40 time steps per cycle, a 1 ps relaxation time and 0.5 ps dephasing time. For slow transitions, repeatedly double the number of time steps until the step is at most 10 fs. A straightforward 40 steps per cycle undersampled the drive work when an expanded PdD cell had a 1.56 meV doublet. Passive rates use 100 K and 300 K. All rates here are per nearest-neighbor pair. No potential has been assigned to farther shells.

Gross gain is $Q=3.65\times10^6 B/W_+$ with $B$ the expected number of reactions in the driven window and $W_+$ the sum of positive drive work in eV. This counts all primary reaction energy, including neutrons, assumes ideal energy delivery and excludes auxiliary power. The incremental numerator removes passive events in a window of equal duration. An additional check assumes ideal recovery of all negative work. These are conditional single-pair estimates. They cannot give a reactor power budget or a bound on every material.

## Independent numerical checks

The [barrier diagnostic](../src/cf/barrier.py) drops each interior knot in turn and predicts its energy from the other energies and forces. The maximum and median absolute discrepancies test interpolation spacing. A separate calculation uses the ground-state inner turning point $r_t$ and energy $E_0$ to evaluate the leading semiclassical probability exponent in decades,

$$
A = \frac{2}{\ln 10}\int_0^{r_t} \sqrt{\frac{V(r)-E_0}{\hbar^2/(2\mu)}}\,dr .
$$

Substitution $r=t^2$ removes the endpoint singularity. The fraction of $A$ below 0.20 Å illustrates how much of the barrier lies outside the sampled region. It is neither a fraction of events nor an uncertainty estimate. The rate uses the wavefunction solution, independently of this diagnostic.

The numerical refinement pass repeats selected direct cases at 64 levels, a 0.0015 Å step and four times the original number of time steps per cycle. The selection includes all six finer palladium paths, the slowly driven cases, the largest gross ratios with and without the preference for finer electronic grids, and the largest upper-level contact weight. The refinement tests the nuclear solver at fixed electronic inputs. Electronic mesh, finite-size and pseudopotential uncertainties remain.

## Reproduction

Install the project as described in the [README](../README.md). The published data support the full nuclear replay and plotting with the base Python dependencies. The tables exclude numerical refinement repeats from the main run count.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf nonlinear --source results/nonlinear --out run/replay --jobs 2 --refine --plot
```

Rebuilding the electronic inputs requires a Quantum ESPRESSO 7.6 build with HDF5 charge restarts, plus the optional Python dependencies. Use a fresh work directory or reuse matching completed points. The full electronic pass is substantially more expensive than the nuclear replay. To inspect inputs without executing the solver, add `--inputs-only` to the first `cf` command. To use verified local pseudopotentials omit `--download` and give their directory with `--pseudo`.

```sh
python -m pip install -e '.[dft]'
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf approach --work run/path-work --out run/paths --pseudo run/pseudo --download --jobs 2
python -m cf.hydrogen_check --work run/h2 --out run/paths/molecule \
    --pseudo run/pseudo --pw pw.x --convergence
cf nonlinear --source run/paths --out run/rebuilt --jobs 2 --refine --plot
```

The [density comparison](redistribution.md) uses the independent `pp.x` postprocessor. The [cell size check](size_check.md) gives a separate command for the doubled cells. Each archived path contains `pw.zip` with the inputs and raw XML, `surface.json` with free energy and force data, and `charge.json` and `profiles.npz` with integrals and axial profiles. Recompute the HDF5 restart files with the above commands for full 3D grids.
