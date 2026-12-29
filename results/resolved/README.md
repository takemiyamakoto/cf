# Fusion rates with both S and D cluster waves

**No tested crystal produced net energy gain. The absolute nuclear rates have not converged.** The strongest result on the preferred electronic grids was **6.60 × 10⁻¹⁰¹** units of primary fusion energy per unit of positive work supplied to the pair. Break-even requires 1. The calculation counts all primary nuclear energy, including neutrons, and omits electrical, cooling and preparation costs.

The new [four-body calculation](../../docs/spinors.md) uses every coefficient of the selected bound-state wavefunctions, including the internal D waves of both deuterons, the triton and helium-3. Across the final three increases of the compact basis the maximum change in the total driven rate fell from **2.04% to 1.52% to 0.95%**. The last spin-two contribution still moved by **1.23%**. The available sizes cannot support a 1% accuracy claim.

![Fusion gain at eight compact basis sizes and maximum successive changes](stability.png)

## Results by crystal

For each material, the [selected drive](spinors/leaders.csv) maximizes the gross gain on the finest available outer electronic grid for each bond and strain, with the direct electronic potential. The rate is the expected number of events per pair divided by that drive's observation time, including the undriven background. The last column holds the material, mesh and drive fixed. Its nearly equal values reflect a common nuclear interaction across a narrow local energy range. The rates and gains depend strongly on the crystal.

| Crystal | Mean driven rate per pair, s⁻¹ | Gross gain at 896 | Rate change, 736 to 896 |
| --- | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 5.15 × 10⁻⁹⁷ | 6.60 × 10⁻¹⁰¹ | +0.949% |
| PdD | 1.02 × 10⁻⁹⁸ | 5.98 × 10⁻¹⁰¹ | +0.949% |
| Tetragonal TiD₂ | 1.30 × 10⁻⁹⁷ | 1.49 × 10⁻¹⁰¹ | +0.949% |
| TiD₁.₅, order 2 | 6.27 × 10⁻⁹⁸ | 7.46 × 10⁻¹⁰² | +0.949% |
| ZrD₂ | 4.64 × 10⁻⁹⁸ | 5.43 × 10⁻¹⁰² | +0.949% |
| Cubic TiD₂ | 3.74 × 10⁻⁹⁸ | 4.39 × 10⁻¹⁰² | +0.949% |
| TiD₁.₅, order 3 | 1.44 × 10⁻⁹⁸ | 1.63 × 10⁻¹⁰² | +0.949% |
| PdD₀.₇₅ | 2.49 × 10⁻¹⁰⁰ | 9.75 × 10⁻¹⁰³ | +0.949% |
| YD₂ | 4.77 × 10⁻¹⁰³ | 2.63 × 10⁻¹⁰⁶ | +0.949% |
| ZrD₁.₅ | 6.98 × 10⁻¹⁰³ | 8.89 × 10⁻¹⁰⁷ | +0.949% |

For the leading TiD₁.₅ result the vacancies are adjacent. Sites 8 and 9 are driven in phase at 300 K with 2% expansion. During 406.1 fs the drive supplies 0.01154 eV to the pair. The calculation gives **2.09 × 10⁻¹⁰⁹ expected events**, of which 9.92 × 10⁻¹¹⁰ produce a proton and triton and 1.10 × 10⁻¹⁰⁹ produce a neutron and helium-3. The calculated releases of 4.02475 and 3.29452 MeV give 7.62 × 10⁻¹⁰³ eV of expected output. Subtracting the undriven contribution gives an incremental gain of 6.56 × 10⁻¹⁰¹.

### Scope of the rerun

We retained the [electronic calculations](../inner/README.md) and weak-loss treatment of driven motion. We reused integrated density matrices for identical spectra and pulse parameters, then recalculated nuclear boundary values, barrier matching, thermal rates and coherent driven fluxes. A second replay of the new model reproduced all seven crystal outputs byte for byte. The standard [reproduction commands](../../docs/spinors.md#reproduction) also calculate the motion from scratch.

| Set | Count | Maximum gross gain |
| --- | ---: | ---: |
| Direct settings on preferred grids | 156 | 6.60 × 10⁻¹⁰¹ |
| Direct settings on all grids | 180 | 1.47 × 10⁻⁸⁹ |
| [All settings including potential checks](spinors/driven.csv) | 720 | 3.40 × 10⁻⁸⁹ |
| [Finer vibrational calculations](spinors/refinement.csv) | 40 | 1.49 × 10⁻⁸⁹ |
| [21 nuclear solutions on the 180 direct drives](spinors/variations.csv) | 3,780 | 1.47 × 10⁻⁸⁹ |

The sets overlap. The much larger values with all grids come from expanded PdD on its coarse outer electronic grid. Refining the vibrational calculation with the electronic input held fixed moved the checked gains by less than 0.004 decades. The electronic sampling still limits the material ranking. The [7,200 level solutions](spinors/levels.csv) cover local nuclear energies of 36.13–46.94 eV. These are matching energies, independent of the thermal energy of the crystal.

## How close are the rates to convergence?

We chose a 1% diagnostic before interpreting the scan. Each direct drive must show changes below 1% in event rate, energy gain, spin-zero gain and spin-two gain at **each of three consecutive increases**. We never fit a D–D reaction datum. The [step table](steps.csv) includes each increase, the [material table](crystals.csv) separates all ten structures, and [individual comparisons](comparison.csv) allow checks at the same drive and grid.

| Basis direction | Final increase | Largest rate change on final step | Largest change in any of four quantities over last three steps | Drives passing |
| --- | --- | ---: | ---: | ---: |
| Compact four-body functions per block | 736 → 896 | 0.949% | 2.29% | 0/180 |
| Internal cluster scales, deuteron and trimer | 6 and 4² → 7 and 5² | 1.08% | 28.77% | 0/180 |
| Relative Gaussian widths | 19 → 21 | 0.00223% | 1.53% | 0/180 |
| Relative radial polynomials | 64 → 80 | <0.000001% | 0.000101% | 180/180 |

Only the polynomial order passes the full test. At 21 requested Gaussian widths the minimum numerical projection rank is 20. The intrinsic, relative-width and polynomial tests keep the compact basis at 192 per block. The 896 calculation uses five deuteron scales and a 3 × 3 trimer grid. Taking the largest size on each axis simultaneously would be a different calculation.

### Undriven pairs at 100 and 300 K

We checked the [360 reference thermal rates](spinors/thermal.csv) and recomputed [1,890 thermal rates](spinors/thermal_variations.csv) from 21 nuclear solutions on the 90 direct combinations of path and temperature. The [thermal test](../../docs/thermal_stability.md) tracks the total rate, both product branches and all six partial rates. At the last compact increase the largest total change was 0.949% and the largest partial change was 1.54%. Across the last three increases, the largest partial change was 2.98%. [All ten crystals](spinors/thermal_steps.csv) passed the polynomial test and all ten failed the other three tests. An undriven pair has no drive work to use as a denominator for gain.

### Why the compact scan stops at 896

The two scattering systems at that size have dimensions 1,984 and 3,904. We kept all generalized eigenvectors. The estimated reciprocal condition numbers of the norm matrices are **1.77 × 10⁻¹⁴** and **5.57 × 10⁻¹⁵**. The new functions are nearly linearly dependent. In the worse sector, the ratio of double-precision machine epsilon to the reciprocal condition number is about 0.04. This indicates a risk of precision loss. It cannot quantify the error in the rate. A larger raw basis in this arithmetic would not provide a trustworthy sub-percent stopping test on its own.

As an [independent solver check](spinors/scattering/direct.csv), we inverted the boundary problem directly at 40 eV. The relative differences in the boundary derivative matrices were 2.35 × 10⁻¹¹ and 4.98 × 10⁻¹². These checks use the same input matrices and cannot detect every error in their construction. More reliable convergence tests would need better conditioned functions or higher precision in the matrix elements, alongside a larger coupled channel space.

## Nuclear physics checks

The Hamiltonian retains the fitted two- and three-nucleon interactions. Removing the old scalar projection also removes the need for its empirical threshold shifts. We omitted the previous phenomenological four-body correction and kept the resulting helium-4 overbinding visible. The [control sequence](../../docs/nested.md) separately tests enlargement of the old projected model, including its fixed four-body correction. Its [largest preferred gain](nested/summary.json) was 9.41 × 10⁻⁹⁹. Even the largest gain among its 720 [primary settings](nested/driven.csv), 4.85 × 10⁻⁸⁷, is far below 1. Differences between model families include several changes to the Hamiltonian and the channels, so they cannot be assigned to the internal D waves alone.

| Compact functions per block | Helium-4 binding, MeV | Proton S(0), keV b | Neutron S(0), keV b |
| ---: | ---: | ---: | ---: |
| 48 | 32.783 | 38.64 | 41.40 |
| 96 | 32.932 | 43.79 | 48.33 |
| 192 | 32.990 | 45.98 | 51.26 |
| 320 | 33.008 | 47.85 | 53.37 |
| 448 | 33.012 | 48.99 | 54.61 |
| 600 | 33.014 | 50.03 | 55.68 |
| 736 | 33.017 | 50.82 | 56.50 |
| 896 | 33.018 | 51.35 | 57.00 |

The [full table](spinors/scattering/convergence.csv) also gives partial waves and current residuals. A published chiral calculation gives [50.8 ± 1.9 and 51.0 ± 1.4 keV b](https://arxiv.org/pdf/2207.01433#page=4). Our proton sum is about 1% above its central value and the neutron sum is about 12% above. Helium-4 is overbound by 4.72 MeV relative to the [28.30 MeV experimental target](https://arxiv.org/pdf/2102.02327#page=10). The remaining discrepancies and basis drift preclude interpreting a close match in one branch as evidence of a converged absolute rate.

The [isolated bound-state study](../../docs/intrinsic.md) reaches 65 Gaussian scales for the deuteron and a correlated expansion with 834 scalar and 962 D components in each three-nucleon state. Those large isolated solutions test the smaller products used in scattering. The calculation keeps all components of the finite products in each collision run. It still omits a complete continuum of excited and breakup states, and treats relative D waves of the incoming pair as compact distortions. A fully untruncated first-principles reaction rate remains unresolved.

## Why the energy conclusion is stronger than the rate estimate

The difficult step is getting appreciable wave amplitude through the screened repulsive barrier. The previously computed [finite-window check](../../docs/window_bound.md) allows arbitrary unitary nuclear interactions confined within 50 fm, including resonant ones. We checked that the crystal path, mesh, levels, drive schedule, duration and work match the [760 archived comparisons](../coupled/window_bound.csv) in both new runs.

With the initial crystal subspace, exterior motion, bath, pulse schedule and work budget fixed, the numerical ceilings are **6.27 × 10⁻⁵¹** for standard cases and **1.41 × 10⁻⁴⁴** for refined cases. They credit at most one event and 4.1 MeV per pair. The wavefunction tails have no certified error bars. These conditional ceilings do not rule out other exterior physics, preparation protocols or materials.
