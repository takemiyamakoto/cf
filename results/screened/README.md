# Crystal-specific screening results

**None of the 720 driven simulations reached energy parity.** The dataset contains 30 material–strain combinations, 6 additional electronic meshes, 3 response models and 2 occupation-width sensitivity checks. Each electronic calculation feeds 20 driven cases (four phases per model or check) and 10 thermal cases (two ionic temperatures each).

![Screening and gain across the ten ideal structures](comparison.png)

## How to read the numbers

The two length columns use unstrained cells. The last three columns show the highest log₁₀ gain for each structure over 3 strains and 4 pulse phases. At every material and strain the table selects the finest available electronic mesh before comparing the gains. A value of −100 corresponds to one part in 10¹⁰⁰ of the drive energy recovered by fusion. Zero is break-even. The apparent precision supports reproducing the calculations. Absolute yields are sensitive to modeling choices.

| Crystal | Bulk length (Å) | Periodic length (Å) | Bulk log₁₀ Q | Periodic log₁₀ Q | Lindhard log₁₀ Q |
| --- | ---: | ---: | ---: | ---: | ---: |
| `PdD075` | 0.358 | 0.511 | -101.08 | -114.37 | -104.67 |
| `TiD2_v2_3` | 0.275 | 0.369 | -102.97 | -110.52 | -108.70 |
| `TiD2_v2_1` | 0.279 | 0.367 | -103.55 | -110.52 | -109.11 |
| `TiD2_tet` | 0.295 | 0.402 | -104.42 | -112.11 | -109.43 |
| `TiD2_v2_2` | 0.290 | 0.382 | -104.64 | -111.66 | -109.89 |
| `TiD2` | 0.294 | 0.400 | -105.18 | -112.94 | -110.32 |
| `PdD` | 0.419 | 0.553 | -107.43 | -116.57 | -110.07 |
| `ZrD2` | 0.431 | 0.483 | -115.86 | -118.08 | -118.21 |
| `ZrD15` | 0.339 | 0.382 | -115.98 | -119.00 | -120.64 |
| `YD2` | 0.536 | 0.554 | -129.11 | -129.84 | -131.91 |

The `TiD2_v2_1`, `TiD2_v2_2` and `TiD2_v2_3` cells have composition TiD₁.₅. Their two vacancies span an edge, a face diagonal and a body diagonal of the tetrahedral-site cube, respectively. The [structure notes](../../docs/crystals.md) describe the ordered approximants and optical proxies.

## Energy accounting at the leading settings

The denominator is positive work per pair at unit efficiency and zero overhead. Gross gain includes passive events. The incremental column gives the largest gain after subtracting passive events for each phase and strain. The final column credits perfect recovery of negative work. The settings maximizing these three ratios can differ.

| Model | Gross leader | Strain | Phase | Gross Q | Incremental Q | Ideal recovery Q |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `bulk` | `PdD075` | +0% | 180° | 8.27 × 10⁻¹⁰² | 2.79 × 10⁻¹⁰² | 8.77 × 10⁻¹⁰² |
| `periodic_ldos` | `TiD2_v2_3` | -2% | 0° | 3.04 × 10⁻¹¹¹ | 2.95 × 10⁻¹¹¹ | 3.71 × 10⁻¹¹¹ |
| `lindhard` | `PdD075` | +0% | 180° | 2.14 × 10⁻¹⁰⁵ | 8.35 × 10⁻¹⁰⁶ | 2.30 × 10⁻¹⁰⁵ |
| `frozen_010` | `TiD2_v2_3` | -2% | 0° | 1.11 × 10⁻¹⁰⁰ | 1.09 × 10⁻¹⁰⁰ | 1.20 × 10⁻¹⁰⁰ |
| `frozen_030` | `PdD075` | +0% | 180° | 1.15 × 10⁻¹⁰¹ | 3.89 × 10⁻¹⁰² | 1.22 × 10⁻¹⁰¹ |

The `frozen` controls change only the occupation width on the same bands. They do not represent separately converged ground states. Including every mesh and both width checks, the most favorable gross ratio was 1.06 × 10⁻⁹⁸ for `PdD` using `frozen_010` on a 6³ electronic grid. Screening assumptions change the ranking. No result identifies a commercially or thermodynamically viable structure.

## What changed for the earlier leader?

In the [original scan](../reference/driven.csv), PdD₀.₇₅ at 2% compression and 180° led with an assumed screening length of 0.20 Å and a gain of 1.1 × 10⁻⁷⁹. For the same structure, strain and phase, the bulk calculation gives 0.422 Å and a gain of 1.7 × 10⁻¹⁰⁷. This compressed cell has only a 4³ electronic mesh. The mesh checks below show why the exact size of this drop is uncertain.

The new bulk leader is **unstrained** PdD₀.₇₅ at 180°. Its expected event count is 1.51 times the undriven count over the same interval. How much comes from constructive interference? Keeping the evolving populations fixed and restoring the interference terms in the [contact calculation](../../docs/dynamics.md#separating-population-transfer-from-contact-interference) raises the integrated count by just **0.12%**. This comparison isolates interference in a single pair's contact probability. Coherence can also affect the populations during the pulses.

## How much can the numerical choices matter?

| Unstrained cell | k grid | Bulk length (Å) | Best log₁₀ Q at that grid, bulk model |
| --- | ---: | ---: | ---: |
| PdD | 6³ | 0.3574 | -101.32 |
| PdD | 10³ | 0.4120 | -106.86 |
| PdD | 14³ | 0.4190 | -107.50 |
| PdD075 | 4³ | 0.4181 | -107.06 |
| PdD075 | 6³ | 0.3582 | -101.08 |
| TiD2 | 6³ | 0.2946 | -106.52 |
| TiD2 | 10³ | 0.2937 | -106.43 |

The [nuclear refinement check](refinement.csv) compares 40 and 64 levels while halving the radial step and quadrupling the number of steps per cycle. Across two structures and all four phases, the largest absolute change in log₁₀ Q was 9.2e-05. Electronic mesh sensitivity is much larger. Neither refinement is a physical error bar.

The maximum relative mismatch between integrated spatial DOS and the band derivative was 1.23e-06. The largest relative residual of the periodic field solve was 7.94e-11. The maximum work–energy imbalance was 1.39e-17 eV. Details and limitations are in the [method guide](../../docs/electronic.md).

## Data

- [Electronic response](response.csv) gives the thermodynamic derivative, screening lengths, mesh and error checks for each electronic solution.
- [Driven pairs](driven.csv), [thermal rates](thermal.csv) and [leaders](leaders.csv) preserve individual results, including the mesh checks. The leaders file keeps a separate maximum for each dataset, material and response model.
- [Summary](summary.json) includes the original mesh series under `main_by_method`, finest available grids under `finest_by_method` and a combined diagnostic over every driven row.
- [Reference grids](electronic), [finer grids](fine) and [dense PdD grids](dense) include the Quantum ESPRESSO inputs, extracted eigenvalues, weights, metadata and spatial fields. Folder suffixes give the signed fractional linear strain.
