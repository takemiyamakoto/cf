# Self-consistent deuteron approach in ten ordered crystals

**No tested pair returned enough energy from fusion to pay for the drive.** Using the finest available grid at each strain and bond, the best direct result was **7.86 × 10⁻¹⁰¹** for an ordered TiD₁.₅ cell with two adjacent vacancies (`TiD2_v2_1`, sites 8–9, +2%, 0°). Even after including all coarser grids and sensitivity variations, the highest gross ratio was **5.08 × 10⁻⁸⁹** for `PdD` (4-5, +2%, 270°) with the `molecule` potential.

The calculation covers 13 symmetry-distinct nearest bonds and three strains, plus six higher-resolution palladium paths. Each path uses 11–13 independent self-consistent Quantum ESPRESSO solutions. The 534 periodic energy and density samples feed 180 direct driven cases and 900 sensitivity cases. The 540 passive calculations use the same nearest pairs at 100 and 300 K. Additional molecular, cell size and numerical checks are counted separately.

## How much does the charge move?

![Electron redistribution and free energy of a pair in cubic TiD₂](approach.png)

In cubic TiD₂, the electron count within 0.50 Å of the midpoint rises by 0.309 when the separation falls from 2.22 to 1.10 Å. After subtracting the effect of moving the densities of the isolated atoms, **0.099 electrons** remain as the change in bonding density. A linear extrapolation from the original sites gives 0.029 electrons. This is a comparison of electron counts. It supplies no multiplier on the fusion rate.

Across the electronic paths, the change in bonding charge within this sphere at 1.10 Å was 0.075–0.111 electrons. The corresponding energy cost was 0.853–2.276 eV. At 0.20 Å, the cost was 37.34–39.76 eV, compared with 65.30–67.11 eV for increasing only the repulsion of two point charges from the same initial separation. The difference includes the environment and all other periodic interactions. It cannot be interpreted as a beam screening energy.

![Axial changes in bonding density for every pair at two separations](profiles.png)

The colored bands show changes in density on the line through the two nuclei. Each row represents a separate pair. Integrals over a sphere include off-axis density and therefore cannot be read directly from the color of the central sample.

### Does linear extrapolation work in the other crystals?

For each unstrained pair, the table compares changes in the number of electrons in the same 0.50 Å midpoint sphere after subtracting the reference atomic densities. The linear column uses a centered difference between displacements of ±0.14 Å at the original separation. The self-consistent column uses the actual 1.10 Å calculation. The last column is the difference. All three columns count electrons. The [definition](../../docs/redistribution.md) depends on the chosen sphere and atomic reference.

| Crystal | Sites | k grid | Initial distance (Å) | Linear | Self-consistent | Difference |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `PdD` | 4-5 | 4³ | 2.8878 | -0.0012 | +0.0772 | +0.0784 |
| `PdD075` | 4-5 | 4³ | 2.8562 | -0.0016 | +0.0772 | +0.0787 |
| `TiD2` | 4-5 | 2³ | 2.2200 | +0.0290 | +0.0992 | +0.0702 |
| `TiD2_tet` | 4-5 | 2³ | 2.1950 | +0.0292 | +0.0976 | +0.0684 |
| `ZrD2` | 4-5 | 2³ | 2.2165 | +0.0252 | +0.0903 | +0.0651 |
| `ZrD15` | 4-6 | 2³ | 2.3875 | +0.0255 | +0.1075 | +0.0820 |
| `YD2` | 4-5 | 2³ | 2.5995 | +0.0250 | +0.1042 | +0.0792 |
| `TiD2_v2_1` | 4-5 | 2³ | 2.2200 | +0.0305 | +0.1011 | +0.0707 |
| `TiD2_v2_1` | 4-8 | 2³ | 2.2200 | +0.0307 | +0.1018 | +0.0711 |
| `TiD2_v2_1` | 8-9 | 2³ | 2.2200 | +0.0312 | +0.1025 | +0.0713 |
| `TiD2_v2_2` | 4-7 | 2³ | 2.2200 | +0.0299 | +0.1006 | +0.0707 |
| `TiD2_v2_2` | 6-7 | 2³ | 2.2200 | +0.0306 | +0.1016 | +0.0710 |
| `TiD2_v2_3` | 4-6 | 2³ | 2.2200 | +0.0302 | +0.1011 | +0.0709 |

In palladium the local slope predicts almost no change, even a slight depletion. The direct calculation finds accumulation in both cells. In the other materials the extrapolation captures the sign but underestimates the magnitude. A large error in extrapolating over roughly an ångström does not measure the nonlinear susceptibility to a weak electric field.

## Energy balance

![Direct gain and sensitivity ranges for all ten structures](gains.png)

Gross gain $Q$ is primary fusion energy divided by positive work delivered to the pair in the simulation window. It credits passive fusion, assumes perfect coupling and omits auxiliary costs. Break-even requires $Q=1$. The initial sites are fixed by each crystal model. The table uses the finest available electronic mesh per strain and pair before selecting the best phase, pair and strain for each material. The two energy columns give the increase in free energy relative to those sites for the leading path.

| Crystal | Pair | Strain | Phase | k grid | Cost at 1.10 Å (eV) | Cost at 0.20 Å (eV) | Gross Q |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `TiD2_v2_1` | 8-9 | +2% | 0° | 2³ | 1.588 | 37.70 | 7.86 × 10⁻¹⁰¹ |
| `PdD` | 4-5 | +2% | 180° | 4³ | 1.373 | 38.32 | 7.08 × 10⁻¹⁰¹ |
| `TiD2_tet` | 4-5 | +2% | 0° | 2³ | 1.660 | 37.88 | 1.79 × 10⁻¹⁰¹ |
| `TiD2_v2_2` | 6-7 | +2% | 0° | 2³ | 1.676 | 37.85 | 9.00 × 10⁻¹⁰² |
| `ZrD2` | 4-5 | +2% | 0° | 2³ | 1.692 | 37.94 | 6.49 × 10⁻¹⁰² |
| `TiD2` | 4-5 | +2% | 0° | 2³ | 1.698 | 37.90 | 5.27 × 10⁻¹⁰² |
| `TiD2_v2_3` | 4-6 | +2% | 0° | 2³ | 1.739 | 37.96 | 1.97 × 10⁻¹⁰² |
| `PdD075` | 4-5 | +2% | 180° | 4³ | 1.489 | 38.63 | 1.14 × 10⁻¹⁰² |
| `YD2` | 4-5 | +2% | 180° | 2³ | 1.977 | 37.41 | 3.16 × 10⁻¹⁰⁶ |
| `ZrD15` | 4-6 | +2% | 0° | 2³ | 2.051 | 38.24 | 1.06 × 10⁻¹⁰⁶ |

After subtracting passive reactions, the leading direct case returned 7.81 × 10⁻¹⁰¹ units of fusion energy per unit of positive work. Its two pulses used 11.54 meV of positive work per pair. The expected number of reactions over 0.4061 ps was 2.48 × 10⁻¹⁰⁹. The integrated count was 166.175 times the passive count in that interval. At the same time-dependent vibrational populations the interference terms in the contact probability changed the count by +1.814%. Coherence can also affect the populations themselves.

### How much does the drive increase fusion?

Across the direct runs on the finest available grids, the largest increase over the undriven count was a factor of **851** for `ZrD15` (4-6, -2%, 0°). The expected count went from 8.58 × 10⁻¹²⁰ to 7.31 × 10⁻¹¹⁷ per pair during the pulse and relaxation window. Its gross gain was only 1.97 × 10⁻¹⁰⁸. A large relative increase can still correspond to a negligible number of events.

Keeping the same time-dependent populations and including the off-diagonal terms at contact increased the integrated count by at most **2.89%**, for `TiD2_tet` (4-5, -2%, 0°). This comparison measures the direct interference term. It does not remove the effect of the drive on the populations or test coherence between distinct pairs.

Across all grids and potential variants, even crediting perfect recovery of negative work, the largest gross ratio was 5.08 × 10⁻⁸⁹. The largest gain from additional reactions above the passive count, using positive drive work, was 9.86 × 10⁻⁹⁴.

The [40-state bound](../../docs/dynamics.md) is deliberately generous. It allows the state maximizing contact to persist at no extra cost for each simulated duration and keeps the original drive budget. Across all direct cases its largest ratio was 4.23 × 10⁻⁶⁹. Enlarging the basis or changing the energy and time budget changes the bound.

## Sensitivity of the conclusion

The [method guide](../../docs/nonlinear.md) defines each variation. The following maxima are taken independently after choosing the finest mesh at fixed pair and strain. Incremental gain removes the passive count, while ideal recovery credits negative drive work against input.

| Model | Leading pair, strain and phase | Gross Q | Incremental Q | Q with ideal recovery |
| --- | --- | ---: | ---: | ---: |
| `direct` | `TiD2_v2_1` (8-9, +2%, 0°) | 7.86 × 10⁻¹⁰¹ | 7.81 × 10⁻¹⁰¹ | 8.52 × 10⁻¹⁰¹ |
| `early_join` | `PdD` (4-5, +2%, 180°) | 1.30 × 10⁻¹⁰⁴ | 9.45 × 10⁻¹⁰⁵ | 1.32 × 10⁻¹⁰⁴ |
| `molecule` | `TiD2_v2_1` (8-9, +2%, 0°) | 2.26 × 10⁻¹⁰⁰ | 2.25 × 10⁻¹⁰⁰ | 2.46 × 10⁻¹⁰⁰ |
| `quartic` | `TiD2_v2_1` (8-9, +2%, 0°) | 5.69 × 10⁻¹⁰¹ | 5.65 × 10⁻¹⁰¹ | 6.17 × 10⁻¹⁰¹ |
| `soft` | `PdD` (4-5, +2%, 180°) | 7.08 × 10⁻¹⁰¹ | 6.33 × 10⁻¹⁰¹ | 9.72 × 10⁻¹⁰¹ |
| `stiff` | `TiD2_v2_1` (8-9, +2%, 90°) | 1.56 × 10⁻¹⁰⁰ | 1.55 × 10⁻¹⁰⁰ | 1.84 × 10⁻¹⁰⁰ |

### How much do the palladium results depend on the electronic grid?

| Crystal and strain | k grid | Energy change for 0.36 Å compression (meV) | First gap (meV) | Best direct Q |
| --- | ---: | ---: | ---: | ---: |
| `PdD` -2% | 2³ | +4.289 | 25.19 | 2.10 × 10⁻¹⁰⁰ |
| `PdD` -2% | 4³ | +33.460 | 48.19 | 1.52 × 10⁻¹⁰⁸ |
| `PdD` 0% | 2³ | -8.074 | 11.30 | 1.36 × 10⁻⁹⁵ |
| `PdD` 0% | 4³ | +18.912 | 38.04 | 7.26 × 10⁻¹⁰⁵ |
| `PdD` +2% | 2³ | -18.410 | 1.56 | 1.76 × 10⁻⁸⁹ |
| `PdD` +2% | 4³ | +6.848 | 27.56 | 7.08 × 10⁻¹⁰¹ |
| `PdD075` -2% | 2³ | +11.821 | 32.72 | 2.34 × 10⁻¹⁰³ |
| `PdD075` -2% | 4³ | +39.173 | 51.76 | 5.70 × 10⁻¹¹⁰ |
| `PdD075` 0% | 2³ | -1.600 | 19.80 | 3.95 × 10⁻⁹⁹ |
| `PdD075` 0% | 4³ | +23.726 | 41.73 | 1.86 × 10⁻¹⁰⁶ |
| `PdD075` +2% | 2³ | -12.745 | 6.88 | 5.43 × 10⁻⁹⁴ |
| `PdD075` +2% | 4³ | +10.811 | 31.44 | 1.14 × 10⁻¹⁰² |

The apparently favorable result for PdD at +2% strain on the coarser grid comes from a shallow double well. Its first two levels are just 1.56 meV apart. The drive then uses very little work over a long window, while the expected fusion count increases by just 0.00194% above the passive count at the phase with the highest gross ratio. On the finer grid the energy cost of a 0.36 Å displacement changes sign, the gap rises to 27.56 meV, and the gross ratio falls by more than eleven orders of magnitude.

In PdD₀.₇₅ at +2%, refining the electronic grid also reverses the sign of the displacement energy, from −12.75 to +10.81 meV. The [doubled-cell comparison](../../docs/size_check.md) tests interactions between repeated pairs. TiD₁.₅ was sampled only on the 2³ mesh. Its apparent 11% lead over PdD is small compared with these uncertainties.

### How much of the barrier is extrapolated?

Only the region down to 0.20 Å was sampled directly. The innermost part contributes **48.1–56.1%** of the ground-state semiclassical suppression exponent. That percentage describes the shape of the barrier. It is separate from the wavefunction calculation of the rate. A [molecular check](../../docs/hydrogen_check.md) found that the all-electron free-space energy difference at 0.20 Å was 0.785 eV lower than the pseudopotential calculation. Transferring the discrepancy to the crystal is a sensitivity test. It cannot establish the actual in-crystal interaction at nuclear distances.

### Numerical checks

- All 534 electronic jobs converged. Each printed [floating-point warnings](../../docs/nonlinear.md#coordinates-and-electronic-calculation) on exit. The archived data passed finite-value, energy, force and charge checks. The cause of the warnings remains unresolved.
- The largest self-consistency error estimate was 4.99e-08 hartree. The largest integrated density discrepancy was 9.99e-11 electrons. See the [independent reconstruction checks](charge_check.json) for 18 field comparisons.
- When each interior electronic point was omitted in turn, the largest absolute energy interpolation error was 0.213 eV.
- The largest work–energy imbalance was 1.73e-17 eV. The maximum contribution to the diagonal contact rate from the top eighth of the basis was 1.57e-10.
- For 36 path and phase combinations, increasing the basis from 40 to 64 levels, halving the radial step and quadrupling the time resolution changed log₁₀ Q by at most 0.00396, a factor of 1.009154 or less.

## Inspect or reproduce the runs

- [Electronic points](points.csv) give the free energy change, projected derivative, charge changes, bare pair and Ewald comparisons. [Barrier checks](barrier.csv) give interpolation and semiclassical diagnostics.
- [Driven pairs](driven.csv), [thermal pairs](thermal.csv), [leaders](leaders.csv), [refinement checks](refinement.csv) and [summary](summary.json) retain the underlying numbers.
- [Conventional grid](paths) and [finer palladium grid](fine) directories include the compressed raw solver inputs and XML plus the axial charge profiles, forces, energies and charge integrals.
- [Method and commands](../../docs/nonlinear.md) explain how to rebuild the data or repeat the nuclear calculation offline. The [previous study](../screened/README.md) used an electronic screening length and prescribed optical spring. Here both the barrier and vibrational levels change.
