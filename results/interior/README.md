# Directly restricted four-body calculation in ten crystals

**No tested crystal recovered its drive energy.** The largest gross gain on the finest available electronic grids was **9.05 × 10⁻¹⁰¹** across 109 nuclear solutions. That value came from a small deuteron basis. The common reference gave **6.93 × 10⁻¹⁰¹** in TiD₁.₅ with adjacent vacancies. A gain of 1 would just repay the positive work delivered to the pair. Experimental losses and the cost of preparing or maintaining the crystal would add to the energy required.

**Total driven and equilibrium rates met the local 1% test in all ten crystals. Individual channels still depend on the matching radius.** This study calculates the kinetic gradients, orbital angular terms and interactions directly in the intersection of the two channel domains, then contracts the excited states and solves the coupled equations. It replaces the [earlier projection](../restricted/README.md) for this comparison. The [derivation and reproduction instructions](../../docs/interior.md) describe the weak boundary convention and numerical limits.

## What the best drive returns

The reference uses the same nuclear solution for every crystal. The surrounding potential, relative-motion states and pulse response distinguish materials, sites and strains. Each row shows the best reference drive on the finest electronic mesh available for each path. The mean rate is the expected event count per pair divided by the pulse duration, including the background. In the last two columns we reselect the best drive for each nuclear solution, then take the smallest and largest gains. These ranges measure sensitivity within the scans. They have no statistical confidence interpretation.

| Crystal | Mean events per pair per second | Reference gain | Minimum best gain | Maximum best gain |
| --- | ---: | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 5.40 × 10⁻⁹⁷ | 6.93 × 10⁻¹⁰¹ | 6.00 × 10⁻¹⁰¹ | 9.05 × 10⁻¹⁰¹ |
| PdD | 1.07 × 10⁻⁹⁸ | 6.28 × 10⁻¹⁰¹ | 5.44 × 10⁻¹⁰¹ | 8.20 × 10⁻¹⁰¹ |
| Tetragonal TiD₂ | 1.36 × 10⁻⁹⁷ | 1.56 × 10⁻¹⁰¹ | 1.35 × 10⁻¹⁰¹ | 2.04 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 6.57 × 10⁻⁹⁸ | 7.83 × 10⁻¹⁰² | 6.78 × 10⁻¹⁰² | 1.02 × 10⁻¹⁰¹ |
| ZrD₂ | 4.86 × 10⁻⁹⁸ | 5.70 × 10⁻¹⁰² | 4.93 × 10⁻¹⁰² | 7.44 × 10⁻¹⁰² |
| Cubic TiD₂ | 3.92 × 10⁻⁹⁸ | 4.60 × 10⁻¹⁰² | 3.99 × 10⁻¹⁰² | 6.01 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.51 × 10⁻⁹⁸ | 1.72 × 10⁻¹⁰² | 1.49 × 10⁻¹⁰² | 2.24 × 10⁻¹⁰² |
| PdD₀.₇₅ | 2.60 × 10⁻¹⁰⁰ | 1.02 × 10⁻¹⁰² | 8.86 × 10⁻¹⁰³ | 1.34 × 10⁻¹⁰² |
| YD₂ | 4.99 × 10⁻¹⁰³ | 2.76 × 10⁻¹⁰⁶ | 2.39 × 10⁻¹⁰⁶ | 3.60 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 7.31 × 10⁻¹⁰³ | 9.33 × 10⁻¹⁰⁷ | 8.08 × 10⁻¹⁰⁷ | 1.22 × 10⁻¹⁰⁶ |

[Per-crystal data](gains.csv) · [Winning pulses](expanded/leaders.csv) · [All direct comparisons](expanded/variations.csv) · [Thermal rates](expanded/thermal_variations.csv)

At 300 K the leading TiD₁.₅ setting uses a 2% expansion, sites 8–9 and in-phase excitation. The 406.113 fs pulse supplies 0.0115375 eV per pair. The expected counts are 1.056 × 10⁻¹⁰⁹ in the proton branch and 1.137 × 10⁻¹⁰⁹ in the neutron branch. With the reference releases of 4.0244 and 3.2941 MeV this returns **7.995 × 10⁻¹⁰³ eV** per pair. Subtracting the undriven background reduces the gain to 6.89 × 10⁻¹⁰¹.

The full [reference run](expanded/summary.json) covers 720 driven and 360 equilibrium settings. Its largest gain including coarse meshes and alternative potentials was 3.57 × 10⁻⁸⁹ in PdD. The 40 [vibrational refinements](expanded/refinement.csv) gave at most 1.56 × 10⁻⁸⁹. Those refinements increase the number of vibrational states from 40 to 64. Electronic mesh resolution is a separate parameter. Of the 180 direct windows, 156 use the finest available electronic grid for their path.

## Combined test on the largest grid

The [joint calculation](joint.csv) includes 20 deuteron states and 64 states per trimer at the same time. It uses 18 widths per open channel and a 33 fm join. The following results refer to each material’s highest-gain pulse at this common point. A passing scan must meet the 1% criterion in every direct driven and thermal setting for the crystal.

| Crystal | Mean events per pair per second | Gross gain | Scans passed out of 6 |
| --- | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 5.68 × 10⁻⁹⁷ | 7.35 × 10⁻¹⁰¹ | 5 |
| PdD | 1.13 × 10⁻⁹⁸ | 6.66 × 10⁻¹⁰¹ | 5 |
| Tetragonal TiD₂ | 1.43 × 10⁻⁹⁷ | 1.66 × 10⁻¹⁰¹ | 5 |
| TiD₁.₅, order 2 | 6.91 × 10⁻⁹⁸ | 8.31 × 10⁻¹⁰² | 5 |
| ZrD₂ | 5.11 × 10⁻⁹⁸ | 6.04 × 10⁻¹⁰² | 5 |
| Cubic TiD₂ | 4.12 × 10⁻⁹⁸ | 4.89 × 10⁻¹⁰² | 5 |
| TiD₁.₅, order 3 | 1.59 × 10⁻⁹⁸ | 1.82 × 10⁻¹⁰² | 5 |
| PdD₀.₇₅ | 2.74 × 10⁻¹⁰⁰ | 1.09 × 10⁻¹⁰² | 5 |
| YD₂ | 5.25 × 10⁻¹⁰³ | 2.93 × 10⁻¹⁰⁶ | 5 |
| ZrD₁.₅ | 7.69 × 10⁻¹⁰³ | 9.90 × 10⁻¹⁰⁷ | 5 |

The [joint pulse calculation](expanded/joint_leaders.csv) again selects the 406.113 fs TiD₁.₅ pulse. It gives **2.306 × 10⁻¹⁰⁹ events per pair**, equivalent to **5.68 × 10⁻⁹⁷ events per pair per second** during the window. The expected yield is **8.483 × 10⁻¹⁰³ eV**, for a gross gain of **7.35 × 10⁻¹⁰¹**. The largest gain in the separate [720-setting check](expanded/joint_summary.json) was 3.79 × 10⁻⁸⁹. The [40 refinements](expanded/joint_refinement.csv) reached 1.65 × 10⁻⁸⁹.

**All ten crystals passed the 1% test for summed rates.** Over all six joint scans the largest step in either the driven or thermal total was 0.4185%. The largest change in total gain was 0.4167%. The stricter test of individual channels passed five scans. Moving the join from 32 to 33 fm changed the spin-zero contribution to the driven gain by up to 1.103%, the spin-zero thermal proton rate by 1.210% and the corresponding neutron rate by 1.024%. Every crystal failed this last channel test.

These percentages measure local changes under the specified refinements. They are **not error bars**. For instance, the leading gain increases by 6.1% between the 26 fm reference and the joint 33 fm calculation. Several basis sizes change along with the radius in that comparison. The fitted force, finite set of angular and breakup states, exterior boundary convention and existing electronic trajectories remain model assumptions.

## Which rates stabilized

Each of the 109 nuclear solutions was applied to 180 direct pulse windows and 90 equilibrium settings. The resulting 19,620 driven and 9,810 equilibrium comparisons use common [crystal trajectories](../../docs/extended_replay.md). For each nuclear input we recalculate the boundary amplitudes, reaction currents, coherent event counts and energy releases. The crystal potentials and pulse histories are held fixed.

A scan passes when every change is below 1% over its final three successive increases. The driven test checks event counts at fixed duration, total gain and the contributions from spin zero and spin two. The thermal test checks the total, both branches and all six partial rates for each crystal at 100 and 300 K. Numerical stability on one scan does not establish simultaneous convergence.

![Maximum changes in event counts, driven observables and thermal rates across the nuclear scans](convergence.png)

| Parameter varied | Final value | Drives passing out of 180 | Worst count change | Worst driven change | Crystals passing thermal test out of 10 | Worst thermal change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Open widths | 18 | 180 | 0.001962% | 0.01236% | 10 | 0.03486% |
| Compact functions | 128 | 180 | 0.3481% | 0.3602% | 10 | 0.7597% |
| Closed widths | 10 | 180 | 0.3293% | 0.7234% | 10 | 0.7568% |
| Deuteron lengths | 6 | 0 | 8.474% | 19.82% | 0 | 15.97% |
| Trimer pairs | 9 | 0 | 0.5353% | 1.19% | 0 | 1.59% |
| Radius, 16 open widths (fm) | 33 | 0 | 0.5879% | 1.347% | 0 | 2.502% |
| Radius, 16 open widths (fm), small grid | 30 | 180 | 0.3511% | 0.7241% | 0 | 1.232% |
| Radius, 17 open widths (fm) | 33 | 180 | 0.2752% | 0.8159% | 10 | 0.8483% |
| Radius, 17 open widths (fm), small grid | 30 | 180 | 0.1461% | 0.2597% | 10 | 0.2825% |
| Radius, 18 open widths (fm) | 33 | 180 | 0.2757% | 0.7698% | 10 | 0.8452% |
| Coulomb nodes, small grid | 40 | 180 | 4.171e-06% | 1.276e-05% | 10 | 2.53e-05% |
| Open widths, small grid | 18 | 180 | 0.002854% | 0.005786% | 10 | 0.01057% |
| Closed widths, small grid | 14 | 180 | 0.01045% | 0.02309% | 10 | 0.02501% |
| Deuteron lengths, extended grid | 7 | 0 | 8.559% | 11.32% | 0 | 10.41% |
| Trimer pairs, extended grid | 16 | 180 | 0.01917% | 0.0782% | 10 | 0.1173% |
| Deuteron lengths, wide grid | 10 | 180 | 0.4933% | 0.5225% | 10 | 0.8595% |
| Radius, 18 open widths (fm), joint grid | 33 | 0 | 0.4185% | 1.103% | 0 | 1.21% |
| Deuteron lengths, joint grid | 10 | 180 | 0.3778% | 0.4318% | 10 | 0.6881% |
| Trimer pairs, joint grid | 16 | 180 | 0.02944% | 0.09513% | 10 | 0.1343% |
| Open widths, joint grid | 18 | 180 | 0.004885% | 0.01042% | 10 | 0.02508% |
| Compact functions, joint grid | 128 | 180 | 0.3117% | 0.3395% | 10 | 0.8753% |
| Closed widths, joint grid | 9 | 180 | 0.1494% | 0.1789% | 10 | 0.59% |

The larger trimer and deuteron grids reduced the changes that appeared on the smaller internal grids. On the 12-state deuteron and 36-state trimer grid, 17 and 18 open widths passed the final radius window. Even there the threshold reaction factor with 18 widths changed from 113.53 to 119.41 keV b between 26 and 33 fm. On the joint grid it changed from 120.15 to 119.38 keV b between 30 and 33 fm. A narrow stable interval is insufficient to establish independence from the radius.

The [calculation notes](../../docs/interior.md#which-bases-are-compared) give the starting grids and the nested subsets. A deuteron length gives two states and each trimer length pair gives four. The main grid is labeled “large” in the plot. The earlier and joint open-width scans test different subsets of the same 18 relative widths.

[Driven steps](steps.csv) · [Final windows](stability.csv) · [Tests by material](crystals.csv) · [Thermal steps](expanded/thermal_steps.csv) · [Basis sequences](expanded/scattering/sequence.csv)

## Checks on the calculation

- The [80 operator examples](expanded/scattering/operators.csv) resolve the gradient and four interaction contributions before the radial surface term. Angular dependence enters the solid harmonics and their derivatives. The 12 scalar overlaps agree with the [independent radial integrals](../restricted/expanded/scattering/restricted.csv) to within 3.4 × 10⁻¹⁶ in absolute value. Tests also compare angular and interaction terms against [derivatives and boundary integrals](../../tests/test_weak_reference.py) and [independent quadratures](../../tests/test_interior_potentials.py).
- The [D–D screen](expanded/scattering/screen.csv) detected a negative shifted-energy pivot at 18 widths with only 16 Coulomb nodes on the small grid at 26 fm in both spin sectors. The same test passed at 24, 32 and 40 nodes. The quadrature scan uses 16 open widths throughout. The small-grid 18-width rate uses 40 nodes. No failed direction was clipped.
- All 218 [selected spin systems](expanded/scattering/diagnostics.csv) passed both positivity tests. The largest relative residual was 7.97 × 10⁻¹³. The largest final relative correction was 1.994 × 10⁻¹⁰, close to the 2 × 10⁻¹⁰ stopping tolerance. Direct refactorization at the collision energy endpoints agreed with the response expansion to within 2.36 × 10⁻¹⁵ relative. Transporting the [same reference solution](expanded/scattering/relocation.csv) from 26 to 40 fm changed partial currents by at most 3.23 × 10⁻¹⁶ relative. Changing where the four-body interaction is cut gives a larger effect.
- An independent [50-digit readout](expanded/precision_audit.csv) of the reference response on the same crystal inputs agreed to within 9.6 × 10⁻¹⁴ relative for event counts and rates and 5.8 × 10⁻¹⁴ for gain. The [second readout](expanded/joint_precision.csv) independently evaluated all 270 direct settings at the joint point. Its largest relative differences were 8.9 × 10⁻¹⁴ for total rates and 5.8 × 10⁻¹⁴ for gain. The direct spatial moments use binary64 with two-word accumulation of signed contributions. The precision check does not cover basis truncation, fitted forces or the electronic input.

## An energy check that does not require a converged nuclear rate

The [finite-time comparison](../../docs/window_bound.md) estimates how much probability can reach an orthogonal reaction record with arbitrary interior dynamics confined inside 50 fm. We verified the same pulse schedules and work budgets and reused the reference tail amplitudes at 300 fm. We allowed 4.5 MeV per event because the smallest deuteron bases give calculated releases up to 4.488 MeV.

The largest [conditional gain ceiling](ceilings.csv) was **8.64 × 10⁻⁵³** across the 156 preferred windows on the 40-level grid. Across all 760 windows including the 64-level refinements the largest ceiling was **1.55 × 10⁻⁴⁴**. This assumes initial population in the retained crystal states, the same exterior evolution and bath, fixed positive work and at most one reaction per pair. The numerical tails have no certified error bars. These estimates concern the specified pulse experiment only. They impose no general limit on other drive protocols or materials.
