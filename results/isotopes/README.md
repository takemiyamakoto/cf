# Proton–deuteron pairs in ten crystals

**Proton–deuteron pairs do far better than D–D and still miss break-even by 86 powers of ten.** The best gain is **1.8 × 10⁻⁸⁶** in TiD₁.₅ (order 1) at +2% strain. A gain of 1 would return the positive work that the drive supplied.

- **Improvement.** The gain rises by 13.2 to 15.4 powers of ten over D–D on all 39 paths with the same contact model.
- **Rate.** The best pulse averages 1.4 × 10⁻⁸² reactions per second for each pair. One cubic centimeter with every pair driven would wait about 7 × 10⁵¹ years for one reaction.
- **Power.** That is 4.0 × 10⁻⁷² W/cm³ of fusion against 2.3 × 10¹⁴ W/cm³ of drive, at 3.2 × 10²² pairs/cm³.
- **Harder drives.** The best gain that is converged and stays below our [escape-energy limit](../../docs/isotopes.md#harder-drives) is 2.9 × 10⁻⁷⁹.

![Best energy gain per crystal for p–D, D–D and D–T pairs](gains.png)

Each row is the p–D path with the highest gain in that crystal. The midpoint column is the slower limit for a pair with unequal masses. It gives 1.0 × 10⁻⁹¹ on the best path.

| Crystal | Bond, strain | p–D rate (s⁻¹) | p–D gain | Above thermal | Midpoint fixed | Six-channel D–D gain | Improvement, contact model (powers of ten) |
|---|---|---:|---:|---:|---:|---:|---:|
| TiD₁.₅ · order 1 | 8–9, +2% | 1.4 × 10⁻⁸² | 1.8 × 10⁻⁸⁶ | 1.8 × 10⁻⁸⁶ | 1.0 × 10⁻⁹¹ | 1.4 × 10⁻¹⁰⁰ | 13.8 |
| PdD | 4–5, +2% | 1.4 × 10⁻⁸⁴ | 1.0 × 10⁻⁸⁶ | 6.2 × 10⁻⁸⁸ | 8.9 × 10⁻⁹² | 3.3 × 10⁻¹⁰⁰ | 13.2 |
| ZrD₂ | 4–5, +2% | 7.3 × 10⁻⁸³ | 8.7 × 10⁻⁸⁷ | 8.6 × 10⁻⁸⁷ | 4.8 × 10⁻⁹² | 5.3 × 10⁻¹⁰¹ | 13.9 |
| Tetragonal TiD₂ | 4–5, +2% | 7.0 × 10⁻⁸³ | 7.9 × 10⁻⁸⁷ | 7.9 × 10⁻⁸⁷ | 4.3 × 10⁻⁹² | 4.2 × 10⁻¹⁰¹ | 14.0 |
| TiD₁.₅ · order 2 | 6–7, +2% | 2.5 × 10⁻⁸³ | 3.0 × 10⁻⁸⁷ | 2.9 × 10⁻⁸⁷ | 1.5 × 10⁻⁹² | 1.4 × 10⁻¹⁰¹ | 14.1 |
| Cubic TiD₂ | 4–5, +2% | 2.2 × 10⁻⁸³ | 2.6 × 10⁻⁸⁷ | 2.6 × 10⁻⁸⁷ | 1.3 × 10⁻⁹² | 1.1 × 10⁻¹⁰¹ | 14.1 |
| TiD₁.₅ · order 3 | 4–6, +2% | 7.5 × 10⁻⁸⁴ | 8.4 × 10⁻⁸⁸ | 8.3 × 10⁻⁸⁸ | 3.9 × 10⁻⁹³ | 2.7 × 10⁻¹⁰² | 14.2 |
| PdD₀.₇₅ | 4–5, +2% | 4.0 × 10⁻⁸⁶ | 1.7 × 10⁻⁸⁸ | 2.2 × 10⁻⁸⁹ | 1.1 × 10⁻⁹³ | 2.1 × 10⁻¹⁰² | 13.6 |
| ZrD₁.₅ | 4–6, +2% | 2.1 × 10⁻⁸⁷ | 2.7 × 10⁻⁹¹ | 2.7 × 10⁻⁹¹ | 8.6 × 10⁻⁹⁷ | 2.3 × 10⁻¹⁰⁶ | 14.8 |
| YD₂ | 4–5, +2% | 1.1 × 10⁻⁸⁸ | 1.9 × 10⁻⁹² | 1.9 × 10⁻⁹² | 6.6 × 10⁻⁹⁸ | 3.4 × 10⁻¹⁰⁷ | 14.5 |

D–T is worse than D–D by 6.8 to 7.9 powers of ten. Its larger S factor and energy release cannot make up for the heavier pair.

## Checks

- **Published HD rate.** With the coefficient and radius of [Koonin and Nauenberg](https://www.newenergytimes.com/v2/library/1989/1989KooninNauenberg.shtml), the free-molecule log₁₀ rate is −54.97. They give −55.0.
- **Six-channel D–D.** The contact model gives 1.850 times the project's full D–D gain on every path. The [exchange factor for identical deuterons](../../docs/isotopes.md#checks) accounts for it, and p–D has none.
- **Convergence.** More levels, a finer radial grid and shorter time steps change the best log₁₀ gain of each crystal by at most 0.0003.

The [methods and limits](../../docs/isotopes.md) give the sources and the assumptions behind each number.

## Files

Columns starting with `log10_` are base-10 logarithms. Rates are per second and per pair.

| File | Contents |
|---|---|
| [paths.csv](paths.csv) | Best pulse phase on each path, for all pairs, with power densities |
| [driven.csv](driven.csv) | Every pulse for D–D, D–T and the three p–D motions |
| [thermal.csv](thermal.csv) | Rates without a drive at 100 K and 300 K |
| [channels.csv](channels.csv) | Contact D–D against the six-channel D–D replay |
| [molecules.csv](molecules.csv) | Free D₂, HD and DT against published rates |
| [convergence.csv](convergence.csv) | Basis, radial and time step tests on the best p–D path of each crystal |
| [drives.csv](drives.csv) | Harder and weaker drives. `trusted` marks converged gains and `within_lattice` marks states below the escape energy |

Run `python -m cf.energy.isotopes --out results/isotopes --jobs 2` to rebuild every file except this one.
