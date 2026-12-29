# Nuclear spread, grid sensitivity and energy return

**No crystal reached break-even.** The highest gross gain on the largest nuclear basis and the latest electronic grids was **3.27 × 10⁻¹⁰⁰** in PdD. A gain of 1 would return the positive work that the drive supplied. The rates are sensitive to the electronic momentum grid, so the ranking and the absolute rates are provisional.

## Spin-zero neutron spread

The largest spread was **0.975832%** over the updated 23-solution scan. We held each crystal setting fixed and divided the largest rate by the smallest, subtracted one and expressed the result as a percentage. The largest change between adjacent levels in any of the seven nuclear scans was 0.618660%.

| Rate | Maximum driven spread | Maximum thermal spread |
|---|---:|---:|
| Spin zero, proton | 0.848196% | 0.848196% |
| Spin zero, neutron | 0.975832% | 0.975832% |
| Singlet D wave, proton | 0.824771% | 0.824770% |
| Singlet D wave, neutron | 0.648692% | 0.648692% |
| Triplet D wave, proton | 0.289432% | 0.289432% |
| Triplet D wave, neutron | 0.352144% | 0.352144% |
| Total | 0.385218% | 0.385218% |

The [historical comparison](nuclear/history.csv) gives **1.124944%** for the old 23 solutions and for the union of all 26. The new window retains 20 solutions. It replaces the two isolated coarse endpoints and the smallest joint basis with three higher-resolution solves. The 40–44 fm matching-radius scan is unchanged. Both spin sectors exactly reproduced the [reference coefficients](nuclear/scattering/validation.csv) in the independent embedded-basis check. These results establish local numerical stability of this model.

## Electronic grids

All ten crystals were rerun. The archive contains 304 combinations of electronic grid and path, 27,968 driven settings and 13,984 thermal settings including the 23 nuclear choices. Each setting includes six product rates. The checks cover 39 bond and strain combinations at the original resolution. All 39 paths reached the finest inner level. The first denser momentum mesh is complete on 31 paths spanning all ten crystals.

- **Inner integration.** All 39 paths passed the three-step test. The largest recent rate change across the available inner comparisons was 0.0777%. This test keeps the inner calculation at Γ.
- **Outer momentum grid.** No path has passed the three-step test. The largest change on the last step for each crystal ranged from 57.7% to 952%. No crystal has passed both electronic tests on every bond and strain.

The first outer refinement requires 397 distinct self-consistent calculations. We stopped after 326 completed because the host reported repeated memory pressure. Only paths with a complete set of separations enter the new rate tables at that mesh. The remaining 71 calculations would complete the first refinement. Further meshes are needed to test three consecutive steps.

The table selects the highest gain among the latest available inputs per path for each crystal. Each rate is a pulse average for one pair. Each of the last two columns gives the worst final step across the available paths, both driven and thermal, including every nuclear response. These tests use the same physical settings on each side. They can involve a different path from the maximizing pulse. The [coverage table](coverage.csv) records missing or insufficient levels and the [leader table](leaders.csv) also gives a common-resolution comparison within each material.

| Crystal | Selected mesh | Rate (s⁻¹) | Gain | Last inner step | Last outer step |
|---|---:|---:|---:|---:|---:|
| PdD | 6³ | 3.60 × 10⁻⁹⁸ | 3.27 × 10⁻¹⁰⁰ | 0.00316% | 520% |
| TiD₁.₅ · order 1 | 4³ | 1.07 × 10⁻⁹⁶ | 1.42 × 10⁻¹⁰⁰ | 0.00144% | 149% |
| ZrD₂ | 4³ | 4.07 × 10⁻⁹⁷ | 5.07 × 10⁻¹⁰¹ | 0.00253% | 952% |
| Tetragonal TiD₂ | 4³ | 3.20 × 10⁻⁹⁷ | 3.76 × 10⁻¹⁰¹ | 0.00148% | 136% |
| TiD₁.₅ · order 2 | 4³ | 1.12 × 10⁻⁹⁷ | 1.37 × 10⁻¹⁰¹ | 0.00129% | 87.6% |
| Cubic TiD₂ | 4³ | 8.48 × 10⁻⁹⁸ | 1.02 × 10⁻¹⁰¹ | 0.00209% | 116% |
| TiD₁.₅ · order 3 | 4³ | 2.27 × 10⁻⁹⁸ | 2.63 × 10⁻¹⁰² | 0.00796% | 57.7% |
| PdD₀.₇₅ | 6³ | 4.60 × 10⁻¹⁰⁰ | 2.09 × 10⁻¹⁰² | 0.000437% | 121% |
| ZrD₁.₅ | 4³ | 1.60 × 10⁻¹⁰² | 2.11 × 10⁻¹⁰⁶ | 0.00713% | 140% |
| YD₂ | 4³ | 9.74 × 10⁻¹⁰⁴ | 5.19 × 10⁻¹⁰⁷ | 0.00128% | 86.4% |

![Rate changes and provisional energy returns for ten crystals](grids.png)

## Energy accounting

The PdD pulse on its 6³ mesh lasted 1,700.78 fs. It received 0.000690467 eV per pair and returned 2.26 × 10⁻¹⁰³ eV in expected fusion energy. Even allowing every archived electronic grid, pulse and nuclear solution, the highest computed ratio was 1.63 × 10⁻⁸⁹. Taking the maximum over the [fixed-work exterior checks](ceilings.csv) gave a conditional gain ceiling of 2.91 × 10⁻⁵¹. This comparison allows 4.5 MeV per event and uses the same initial states, exterior potentials, times and work budgets. It cannot establish a bound for arbitrary crystals or drives.

The [methods and commands](../../docs/refined.md) explain which parameters are fixed. The [driven](driven.csv) and [thermal](thermal.csv) files store base-10 logarithms of the rates. A column ending in `_s` is a rate per second. Pulse counts and gains are dimensionless. Further evidence includes the [nuclear spread by path](nuclear_spans.csv), [all nuclear steps](nuclear/changes.csv), [electronic steps](steps.csv), [path decisions](paths.csv), [inner energy knots](inner), [plane-wave evidence](outer) and [symmetry controls](symmetry.csv).
