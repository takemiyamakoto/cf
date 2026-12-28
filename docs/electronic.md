# From a crystal to a screening estimate

The original [scan](validation.md) treated the electronic screening length as an independent variable. Here the cell composition, ordering and strain determine the Kohn–Sham bands and the spatial distribution of states near the chemical potential. No screening length is fitted to fusion data, selected to maximize a rate or carried over from a neighboring structure.

There are two distinct physical problems. A first-principles electronic calculation can determine a crystalline metal's *long-wavelength intraband response* within a specified density functional and numerical resolution. Two deuterons approaching within a fraction of an ångström also probe short wavelengths, nonlinear rearrangement and the electronic structure of the highly displaced configuration. Three approximations below test that extrapolation. None solves the complete electronic and nuclear many-body problem.

## Electronic inputs

[Quantum ESPRESSO](https://doi.org/10.1088/0953-8984/21/39/395502) version 7.6 was run locally using the [plane-wave self-consistent solver](https://www.quantum-espresso.org/Doc/INPUT_PW.html) and the [real-space postprocessor](https://www.quantum-espresso.org/Doc/INPUT_PP.html). Each distinct structure and strain has its own converged electronic solution. The calculations use the same [ideal geometries](crystals.md) as the earlier run. Primitive reduction by spglib preserves volume per atom. Deuterons have hydrogen's electronic charge and the deuterium mass. The mass affects vibrational motion, not this fixed-ion electronic problem.

| Setting | Value |
| --- | --- |
| Exchange and correlation | [PBE](https://doi.org/10.1103/PhysRevLett.77.3865), nonmagnetic, scalar relativistic |
| Pseudopotentials | [PSlibrary](https://doi.org/10.1016/j.commatsci.2014.07.043) 1.0.0, ultrasoft RRKJ |
| Wavefunction and charge-density cutoffs | 56 Ry and 580 Ry |
| Occupations | Fermi–Dirac, energy width 0.20 eV |
| Self-consistency threshold | 10⁻⁷ Ry per primitive cell |
| Electronic k mesh | Γ-centred 6³ for cells with up to 3 atoms, 4³ for larger cells |
| Reference grid | 10 geometries × 3 linear strains (−2%, 0, +2%) |
| Finer meshes | 10³ for unstrained PdD and TiD₂, 6³ for unstrained PdD₀.₇₅ |
| Densest meshes | 14³ for PdD at all 3 strains |

The electronic smearing stabilizes metallic Brillouin-zone integration. It is much larger than the thermal energy of the ionic bath at 300 K. The underlying occupations allow the odd electron counts in several primitive cells. No spin ordering is searched. The cells remain unrelaxed and the calculation tests neither elastic nor thermodynamic stability. Cutoffs meet the suggested minima in the pseudopotential headers. Further tests would be needed to establish cutoff, band-count and k-grid convergence for every cell.

The input generator verifies the SHA-256 digest of each [pseudopotential](https://pseudopotentials.quantum-espresso.org/legacy_tables/ps-library) and records the filenames and hashes in each electronic archive. Explicit electrons per atom are H 1, Pd 18, Ti 12, Zr 12 and Y 11. The files remain available from the publisher. They are not redistributed here.

## Long-wave electronic response

For each saved band table, solve for the chemical potential $\mu$ satisfying the electron count. Let $f_{nk}=1/[1+\exp((\epsilon_{nk}-\mu)/\sigma)]$ and $w_k$ be the XML k-point weights **including** spin, which sum to two. The fixed-band response per volume is

$$
N=\sum_{nk} w_k f_{nk},\qquad
g=\frac{1}{V}\left.\frac{\partial N}{\partial \mu}\right|_{\epsilon}
=\frac{1}{V\sigma}\sum_{nk}w_k f_{nk}(1-f_{nk}).
$$

Here $V$ is the primitive cell volume in Å³, energies are in eV and $g$ counts states per eV per Å³. The program independently checks charge neutrality, the chemical potential against the self-consistent result and the analytic derivative against a central finite difference. It also records the largest occupation of the highest band over k points. This helps detect band truncation.

For a metal the static independent-particle susceptibility approaches $-g$ in the small, nonzero wave-vector limit. Combining this term with Coulomb electrostatics gives

$$
\kappa^2=4\pi Cg,\qquad \ell=1/\kappa,\qquad C=e^2/(4\pi\epsilon_0)\simeq14.400\;\mathrm{eV\,Å}.
$$

See [Herbst and Levitt, Eqs. 38–44](https://arxiv.org/pdf/2009.01665#page=7). An exactly uniform potential shift at fixed electron count simply moves the chemical potential. Treating that shift as a physical charge perturbation would produce an incorrect zero response. Deducing the derivative from a fixed spectrum also omits changes to the exchange-correlation potential induced by a perturbation.

## Three ways to use the electronic information

| Code in the tables | Input to the pair calculation |
| --- | --- |
| `bulk` | Extend $-g$ to all wave numbers. This gives the Yukawa kernel $C\exp(-r/\ell)/r$ with the calculated bulk length. This is the direct replacement for the three trial lengths in the old model. |
| `periodic_ldos` | Use the Fermi-level local density of states on the actual 3D grid, solve a [periodic screened Poisson equation](localfield.md) and match its long-wave response to an effective length. The pair calculation uses that length. |
| `lindhard` | Preserve the bulk small-wave-number limit while reducing the electronic response at large wave numbers with a [static electron-gas model](lindhard.md). The characteristic wave number uses all explicit electrons, including semicore states. |

The periodic solver uses `pp.x` with `plot_num=3` at the Fermi energy. The cube is expressed per Ry per bohr³. Before using it, the calculation converts units and compares its integral with the band derivative. The ultrasoft reconstruction and finite Fourier grid can give small negative lobes near nuclei. For a positive local susceptibility magnitude, we clip those lobes and restore the original integral. The removed negative mass divided by the original integral appears as `negative_ldos_fraction`. The bulk and Lindhard results do not use the clipped field.

Two additional checks, `frozen_010` and `frozen_030`, reweight the saved bands with 0.10 and 0.30 eV occupations. Each solves charge neutrality again with the adjusted width. These are smearing sensitivity checks on a fixed self-consistent spectrum. The changed occupations are not fed back into the Kohn–Sham potential.

## From screening to energy accounting

Each method supplies its own short-distance correction in the [radial pair potential](pair.md). The constant, slope and curvature at equilibrium are subtracted on the compressed side to preserve the input vibration. Thus the optical energy remains the one used in the reference scan. Screening does not enter again as a multiplier on the nuclear rate. The thermal calculation sums shells out to 4.2 Å. The [two-pulse dynamics](dynamics.md) use the nearest shell and the original four phases. The 40-level basis, 0.003 Å step, 40 time steps per cycle and all drive and bath settings remain fixed.

The ratio $Q$ divides expected primary fusion energy by positive work in one window. $Q=1$ means energy parity for that budget. The tables include passive fusion in gross $Q$, separately record the incremental energy relative to an undriven pair and track net work. The summary also includes the most generous work-recovery comparison, which credits all negative kicks and uses the still-positive net work as the input. There is no assumed power supply loss or auxiliary cost. This is an idealized pair calculation and cannot establish a device power balance.

## Reproduction

Install the Python project as described in the [README](../README.md). The prepared [electronic data](../results/screened) suffice for a new numerical run. No network connection or electronic-structure executable is needed once dependencies are installed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf screened --source results/screened --out run/replay --jobs 2 --refine --plot
```

The optional `--refine` flag repeats the bulk-response nuclear calculation for two contrasting test points. It compares 40 levels, a 0.003 Å grid and 40 steps per cycle to 64 levels, a 0.0015 Å grid and 160 steps per cycle at all four phases. The test points are unstrained PdD₀.₇₅ on the finer electronic mesh and the compressed third TiD₁.₅ vacancy arrangement.

To repeat the electronic calculations, make Quantum ESPRESSO 7.6's `pw.x` and `pp.x` available on the path or supply their paths with `--pw` and `--post`. Use a fresh work directory. This step is much more expensive than replaying the archived data. The first command below downloads the five named files from Quantum ESPRESSO. To use a pre-populated directory instead, omit `--download` and set `--pseudo`.

```sh
cf electronic --work run/qe --out run/ab-initio --download --jobs 2
cf screened --source run/ab-initio --out run/check --jobs 2 --refine --plot
```

Use `--inputs-only` on the electronic command to create the input decks without launching DFT. Completed calculations in the same work directory can be resumed with matching inputs. Each worker runs single-threaded. The generated dataset contains `pw.in`, `pp.in`, the relevant self-consistent band and cell data in `bands.json`, and `field.npz` containing the uncorrected local DOS in states/(eV Å³) as a float32 array named `ldos_ev_a3`. This precision exceeds that of the printed cube. Large restart files remain in the work directory.

## Limits of this rerun

The macroscopic response is determined from first-principles bands. The contact barrier remains a model. In particular, the calculation omits the finite-wave-vector microscopic dielectric matrix, interband polarizability, dynamic screening, nonlinear electron redistribution along a compressed D–D path, lattice relaxation and changes in phonon lifetimes. Calculating the [full reciprocal-space response](https://gpaw.readthedocs.io/documentation/tddft/dielectric_response.html) and comparing it to converged constrained electronic energies along several inequivalent pair paths would test the extrapolation. A beam screening energy measured for incident ions cannot substitute for the bound-state response.
