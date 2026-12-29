# The D–D potential below 0.20 Å in ten crystals

**No case reached energy break-even.** Replacing the quadratic extrapolation with periodic electronic calculations raised the modeled gain by **68–76%** across the 180 matched driven cases. The largest gain on the finest available outer grid for each pair and strain rose from **7.86 × 10⁻¹⁰¹ to 1.35 × 10⁻¹⁰⁰**. Gain must reach 1 to return the work delivered to the pair. The change was too small to alter that conclusion, even before including energy losses and auxiliary power.

## What changed in the barrier

The [previous calculation](../nonlinear/README.md) stopped solving for electrons at 0.20 Å and extrapolated inward. The new [periodic calculation](../../docs/inner_dft.md) uses bare Coulomb charges for the two active deuterons. It solves for the electrons at fixed nuclear positions throughout the cell. The rest of the crystal uses pseudopotentials. The [nuclear replay](../../docs/inner_replay.md) interpolates between calculated values and reuses the previous outer potential from 0.20 Å outward.

We separate the point-charge potential into the mutual repulsion $C/r$ and a finite part $W(r)$. This avoids subtracting two divergent energies. At zero separation, only the finite part has a value. The electrons experience one source of charge $+2e$ in the crystal. The total point-charge repulsion diverges. The electronic calculation supplies no nuclear binding energy.

![Finite energy changes on approaching coalescence in unstrained cubic titanium deuteride](potential.png)

In unstrained cubic TiD₂ the full energy cost relative to the original sites rose from 38.15 eV at 0.20 Å to **105.41 eV at 0.10 Å** and **1,398.82 eV at 0.01 Å**. The old values at the latter two separations were 107.15 and 1,402.13 eV. The electron response lowers the barrier by a few eV, while the bare repulsion continues to grow.

Across all 39 geometries $W(0)-W(0.20\,\text{Å})$ ranged from −7.455 to −7.243 eV. The new finite energy at zero was 3.26–3.53 eV below the quadratic prediction. In a separate [semiclassical check](barrier.csv), the region below 0.20 Å accounted for 48–56% of the suppression exponent. For unstrained cubic TiD₂ its contribution fell from 58.794 to 58.563 decades. The reported gains come from the radial quantum solution and driven dynamics, without an extra semiclassical multiplier.

## Results by crystal

![Effect of the direct inner calculation on all ten crystals and distance from parity](gains.png)

The table selects the finest available **outer** electronic grid for each strain and bond, then the largest direct gain for each crystal. The inner calculation uses Γ throughout. Each leading case has +2% linear strain, the upper edge of the three tested values. Pair numbers are zero-based indices in the [periodic cells](../../docs/nonlinear.md#coordinates-and-electronic-calculation). The finite change is relative to 0.20 Å. The total energy cost at 0.10 Å is relative to the original sites. The last column compares gross gain with the old calculation at the same pair, strain, outer grid and second-pulse phase.

| Crystal | Pair | Phase | Outer grid | Finite change to zero (eV) | Cost at 0.10 Å (eV) | Gross gain | Factor |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| TiD₁.₅, order 1 | 8–9 | 0° | 2³ | −7.364 | 104.95 | 1.35 × 10⁻¹⁰⁰ | 1.716 |
| PdD | 4–5 | 180° | 4³ | −7.273 | 105.63 | 1.22 × 10⁻¹⁰⁰ | 1.725 |
| Tetragonal TiD₂ | 4–5 | 0° | 2³ | −7.299 | 105.17 | 3.04 × 10⁻¹⁰¹ | 1.698 |
| TiD₁.₅, order 2 | 6–7 | 0° | 2³ | −7.296 | 105.15 | 1.52 × 10⁻¹⁰¹ | 1.693 |
| ZrD₂ | 4–5 | 0° | 2³ | −7.302 | 105.22 | 1.11 × 10⁻¹⁰¹ | 1.707 |
| Cubic TiD₂ | 4–5 | 0° | 2³ | −7.307 | 105.18 | 8.96 × 10⁻¹⁰² | 1.699 |
| TiD₁.₅, order 3 | 4–6 | 0° | 2³ | −7.298 | 105.25 | 3.34 × 10⁻¹⁰² | 1.695 |
| PdD₀.₇₅ | 4–5 | 180° | 4³ | −7.334 | 105.91 | 1.99 × 10⁻¹⁰² | 1.749 |
| YD₂ | 4–5 | 180° | 2³ | −7.329 | 104.67 | 5.36 × 10⁻¹⁰⁶ | 1.695 |
| ZrD₁.₅ | 4–6 | 0° | 2³ | −7.361 | 105.49 | 1.82 × 10⁻¹⁰⁶ | 1.714 |

### Where the energy goes

For TiD₁.₅ with adjacent vacancies, the two pulses delivered 11.54 meV of positive work to the pair over 406 fs. The modeled number of reactions rose from 2.56 × 10⁻¹¹¹ without the drive to 4.26 × 10⁻¹⁰⁹ with the drive, a factor of 166. The [previous driven calculation](../nonlinear/README.md#energy-balance) gave 2.48 × 10⁻¹⁰⁹. Changing the potential and switching on the drive are two separate comparisons.

Crediting 3.65 MeV per primary reaction gives an expected 1.56 × 10⁻¹⁰² eV per pair during that window. Dividing by positive work gives the gross gain of 1.35 × 10⁻¹⁰⁰. Subtracting passive reactions first gives 1.34 × 10⁻¹⁰⁰. These estimates assume perfect coupling and recovery of the full fusion energy, including any neutron energy. Strain, preparation, cooling, repeated loading and conversion to electricity are outside the budget.

## How much do the numerical choices matter?

The main calculation comprises 13 distinct nearest pairs at −2%, 0 and +2% strain. There are 17 self-consistent energies per geometry, giving **663 electronic solutions**. Of these, 429 are at positive separations below 0.20 Å and another 39 are at zero. The smallest positive separation is 10⁻⁸ Å, the starting point of the numerical radial solution. Distances this small test the electronic limit. A point-charge model cannot resolve nuclear structure.

Six extra palladium outer grids bring the number of combined paths to 45. Each path has four pulse phases at 300 K and two undriven temperatures, 100 and 300 K. Repeating this for the three new variants and one control gives [720 driven simulations](driven.csv) and [360 thermal calculations](thermal.csv). Thermal rates for the direct potential rose by factors of 1.67–1.76 against their matched controls. The four rows below use the same outer grid selection as the crystal table.

| Treatment | Best gross gain | Leading crystal |
| --- | ---: | --- |
| Previous quadratic, rerun | 7.86 × 10⁻¹⁰¹ | TiD₁.₅, order 1 |
| Direct energies through 0.20 Å | 1.35 × 10⁻¹⁰⁰ | TiD₁.₅, order 1 |
| Match the slope as well as the value at 0.20 Å | 1.35 × 10⁻¹⁰⁰ | TiD₁.₅, order 1 |
| Use inner energies through 0.40 Å | 3.11 × 10⁻¹⁰⁰ | PdD |

The direct join is continuous in energy. Its outer slope minus its inner slope ranges from −10.61 to −8.51 eV/Å. Moving the join to 0.40 Å changes the leading material. This sensitivity and the grid comparison below make a reliable ranking impossible.

**Including the coarser palladium grids**, the largest direct gain was 3.01 × 10⁻⁸⁹. For expanded PdD it dropped to 1.22 × 10⁻¹⁰⁰ on the finer outer grid. The largest gross gain across all 540 new cases was **6.95 × 10⁻⁸⁹**, on the coarser PdD grid with the 0.40 Å join. The drive raised that count by only about 0.002% above the passive count. Even with perfect recovery of negative drive work, the maximum gross ratio rounds to 6.95 × 10⁻⁸⁹. Across the 540 cases, the largest return from reactions above the passive count was 1.35 × 10⁻⁹³ per unit of positive work.

### Independent checks

- Every primary electronic solution met the convergence criterion. The largest field residual was 2.99 × 10⁻⁷ hartree. Integrated occupations differed from the specified electron count by less than 7 × 10⁻¹³ electrons. Integrating the density on the spatial grid gave differences up to 0.1245 electrons per cell. A [native operator check](checks/native.json) for PdD₀.₇₅ agreed with the batched energy to within 1.1 × 10⁻⁹ eV.
- We solved the path inward in unstrained TiD₂ and PdD₀.₇₅ using nine withheld separations each. The largest difference from interpolation was 0.00256 eV. The [control table](checks.csv) compares changes from 0.20 Å through coalescence. A denser spatial grid shifted these changes by at most 0.00158 eV. Adding two g shells at the midpoint changed the curve by at most 0.00231 eV. Expanding the s, p and d basis and adding f shells changed it by at most 0.00985 eV. We excluded other exploratory basis sets that triggered [integration diagnostics](../../docs/inner_dft.md#what-the-checks-can-establish).
- Replacing Γ by a single zone-corner point in unstrained PdD shifted the finite change to zero by **0.199 eV**, almost as much as the spread across all 39 primary geometries. Neither sampling establishes crystal momentum convergence. The two [electronic solvers](../../docs/inner_dft.md) also differ in basis and pseudopotentials. The [outer runs](../../docs/nonlinear.md#coordinates-and-electronic-calculation) converged but printed unresolved floating-point flags on exit. Their archived energies and forces were checked again against the XML.
- In [isolated D₂](../../docs/united_atom.md) the electronic energy fell by 7.20477 eV from 0.20 Å to coalescence. The endpoint agreed with an independent helium solution within 0.18 microelectronvolts. The molecular curve serves only as a check.
- The quadratic reruns reproduce the earlier driven and thermal results. In [36 higher-resolution comparisons](refinement.csv), increasing the vibrational basis from 40 to 64 levels, halving the radial step and refining the time steps changed the gain by at most 0.00396 in log₁₀ units, less than 1%. This checks numerical resolution at fixed electronic input.

These are model results for one constrained pair repeated in a fixed periodic cell. The calculation assumes instantaneous electronic equilibration, uses approximate PBE density functional theory and retains a [phenomenological nuclear contact rate](../../docs/pair.md). It does not determine the strong nuclear force from first principles, establish crystal stability or bound every possible way to drive a solid.

## Data and reproduction

[Electronic energies by geometry](periodic) · [Potentials](points.csv) · [Barrier diagnostics](barrier.csv) · [Best cases](leaders.csv) · [Summary](summary.json) · [Control calculations](checks) · [Molecular check](molecule/check.json)

Use the [replay instructions](../../docs/inner_replay.md#reproduce-the-replay) for the archived inputs or the [electronic calculation instructions](../../docs/inner_dft.md#reproduction) to rebuild the short-distance data.
