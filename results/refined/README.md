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

All 39 bond and strain paths now have 2³ and 4³ momentum grids. The 6³ grid is complete on 39 paths. The archive includes 468 combinations of path, inner quadrature and momentum mesh. We calculated all six reaction channels for 43,056 driven settings and 21,528 thermal settings across 23 nuclear solutions.

- **Real-space integration.** All 39 paths passed three successive refinements at fixed Γ sampling. The largest change across the three steps was 0.07776%.
- **Momentum sampling.** No path passed the 2³ to 4³ step. From 4³ to 6³, 3 of 39 paths passed. A pass requires less than 1% change in every rate for both driven and thermal conditions. No crystal has three consecutive passes for every bond and strain.

The [comparison by bond and strain](momentum.md) shows each step separately. At 6³ the worst rate change in PdD was 520.48%. That step was a rise by a factor of 6.2. It followed a fall by a factor of up to 2.7 × 10⁹ from 2³ to 4³, which the percentage column can only show as 100%. The table gives both factors. The unstrained cubic TiD₂ path changed by 12.18%, down from 112.67% on the preceding step.

The unstrained YD₂ path changed by up to **35.55%** under the drive and **38.16%** at thermal equilibrium from 4³ to 6³. The [earlier snapshot](https://github.com/takemiyamakoto/cf/tree/318e12f/results/refined) records the interruption during the 34-path replay. The resumed scan completed that comparison. We independently summed the six reaction channels and checked the energy return for every pulse in this archive.

The original plane-wave logs reported floating-point exceptions at exit. All 746 archived XML outputs passed the convergence and finiteness checks. A [revised solver and matched controls](../../docs/refined.md#isolating-the-floating-point-signals) reproduced the tested electronic energies and forces without those warnings. We retained the original logs and their starting-density records.

The [ZrD₁.₅ path at +2% strain](outer/k6/ZrD15_+0.0200_4-6) spans the change of solver. Points 00–03 used the original executable. Points 04–11 completed with all four exception flags clear in the revised build. The largest rate change from 4³ to 6³ was **11.43%** for driven settings and **12.30%** for thermal settings. The highest gain on this path was **2.35 × 10⁻¹⁰⁶** on the largest nuclear basis. The grid comparison includes the change in linear algebra implementation, so it cannot isolate a pure mesh effect.

**The scan stops at 6³.** Finer grids could change the order of the crystals. We do not expect them to change the energy conclusion, because the [fixed-work ceiling](#energy-accounting) stays below 3 × 10⁻⁵¹ on every grid tested, including the coarsest.

PdD leads only at +2% strain, the edge of the tested range. Its calculated vibration there is 24.3 meV, down from 35.2 meV in the unstrained crystal. A softer vibration makes the pair easier to bring together. Treat its first place as provisional.

The table selects the highest gain among the latest available inputs per path for each crystal. Each rate is a pulse average for one pair. Each of the last two columns gives the worst final step across the available paths, both driven and thermal, including every nuclear response. These tests use the same physical settings on each side. They can involve a different path from the maximizing pulse. The [coverage table](coverage.csv) records missing or insufficient levels and the [leader table](leaders.csv) also gives a common-resolution comparison within each material.

| Crystal | Selected mesh | Rate (s⁻¹) | Gain | Last inner step | Last outer step |
|---|---:|---:|---:|---:|---:|
| PdD | 6³ | 3.60 × 10⁻⁹⁸ | 3.27 × 10⁻¹⁰⁰ | 0.00316% | 520.5% |
| TiD₁.₅ · order 1 | 6³ | 1.04 × 10⁻⁹⁶ | 1.37 × 10⁻¹⁰⁰ | 0.00144% | 4.553% |
| ZrD₂ | 6³ | 4.27 × 10⁻⁹⁷ | 5.32 × 10⁻¹⁰¹ | 0.00253% | 5.339% |
| Tetragonal TiD₂ | 6³ | 3.58 × 10⁻⁹⁷ | 4.21 × 10⁻¹⁰¹ | 0.00148% | 12.81% |
| TiD₁.₅ · order 2 | 6³ | 1.12 × 10⁻⁹⁷ | 1.37 × 10⁻¹⁰¹ | 0.00129% | 5.086% |
| Cubic TiD₂ | 6³ | 9.44 × 10⁻⁹⁸ | 1.14 × 10⁻¹⁰¹ | 0.00209% | 12.44% |
| TiD₁.₅ · order 3 | 6³ | 2.34 × 10⁻⁹⁸ | 2.72 × 10⁻¹⁰² | 0.00796% | 5.179% |
| PdD₀.₇₅ | 6³ | 4.60 × 10⁻¹⁰⁰ | 2.09 × 10⁻¹⁰² | 0.000437% | 121.1% |
| ZrD₁.₅ | 6³ | 1.77 × 10⁻¹⁰² | 2.35 × 10⁻¹⁰⁶ | 0.00713% | 13.8% |
| YD₂ | 6³ | 6.44 × 10⁻¹⁰⁴ | 3.40 × 10⁻¹⁰⁷ | 0.00128% | 39.65% |

![Rate changes and provisional energy returns for ten crystals](grids.png)

## Errors beyond the grids

The tests above measure numerical stability. Two known errors are larger than their 1% target.

- **Hydrogen pseudopotential.** An [isolated D₂ comparison](../../docs/hydrogen_check.md) puts the outer electronic curve 0.785 eV too high at 0.20 Å. Adding that shift raises the best gain of each path by a factor of [2.04 to 2.12](pseudopotential.csv). The largest becomes 6.81 × 10⁻¹⁰⁰. The gains on this page leave the shift out.
- **Nuclear forces.** The largest basis gives S(0) = 56.4 keV b for the proton branch and 61.9 keV b for the neutron branch. The [Bosch–Hale fit](../../docs/beam.md#nuclear-reactions) to measurements gives 55.6 and 53.7. No D–D reaction data entered the model.

The rigid lattice and single moving coordinate add an error we have not estimated. The [methods](../../docs/refined.md#errors-that-finer-grids-cannot-remove) explain both comparisons.

## Energy accounting

The PdD pulse on its 6³ mesh lasted 1,700.78 fs. It received 0.000690467 eV per pair and returned 2.26 × 10⁻¹⁰³ eV in expected fusion energy. Even allowing every archived electronic grid, pulse and nuclear solution, the highest computed ratio was 1.63 × 10⁻⁸⁹. Taking the maximum over the [fixed-work exterior checks](ceilings.csv) gave a conditional gain ceiling of 2.91 × 10⁻⁵¹. On the latest grids alone the ceiling is 1.23 × 10⁻⁵². This comparison allows 4.5 MeV per event and uses the same initial states, exterior potentials, times and work budgets. It cannot establish a bound for arbitrary crystals or drives.

The [methods and commands](../../docs/refined.md) explain which parameters are fixed. The [driven](driven.csv) and [thermal](thermal.csv) files store base-10 logarithms of the rates. A column ending in `_s` is a rate per second. Pulse counts and gains are dimensionless. Further evidence includes the [nuclear spread by path](nuclear_spans.csv), [all nuclear steps](nuclear/changes.csv), [electronic steps](steps.csv), [path decisions](paths.csv), [inner energy knots](inner), [plane-wave evidence](outer) and [symmetry controls](symmetry.csv).
