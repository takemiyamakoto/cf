# Tensor-driven fusion in ten crystals

**No simulated case reached net energy gain.** On the preferred electronic grids the largest combined energy return was **4.86 × 10⁻¹⁰¹** per unit of positive drive work. The leading pair was TiD₁.₅ with adjacent vacancies at 2% expansion. Including the spin-quintet tensor transition increased the calculated energy return by **6.70×** at the same settings. The model credits every unit of primary reaction energy and assumes no drive delivery loss, cooling cost or electrical conversion loss. Break-even requires a return of 1.

![Energy gains from the two incoming spin states separately and together](gains.png)

## What changed

We computed the [tensor-induced transition between four-nucleon waves](../../docs/tensor.md). The two competing product channels are a proton with a triton and a neutron with helium-3. Each can emerge in either a spin-zero or a spin-one D wave. These four currents account for 85.1% of the calculated fusion energy for the leading pair. We **add probabilities** from these orthogonal final states and from the [earlier singlet calculation](../nuclear/README.md). No published fusion probability enters either calculation.

The reaction model uses effective forces determined by other nuclear data. Its tensor amplitude is first order in the interaction, and its rate starts at second order. This is a partial microscopic calculation. It omits repeated tensor interactions, a consistent higher-order refit and higher incident partial waves. Its absolute rates have significant theoretical uncertainty. Each crystal enters through the screened potential, the bound wavefunctions, their local energies and the driven state. The force between nucleons is the same in every material.

## Energy return by structure

For every bond and strain we use the finest available outer electronic grid, then select the highest combined gain in the direct-potential runs of each structure. The [ten selected rows](leaders.csv) specify the exact settings. The partial gains already include the $1/9$ singlet and $5/9$ quintet statistical weights for independently unpolarized sites.

| Structure | Singlet contribution | Tensor contribution | Combined gain |
| --- | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 7.26 × 10⁻¹⁰² | 4.13 × 10⁻¹⁰¹ | 4.86 × 10⁻¹⁰¹ |
| PdD | 6.58 × 10⁻¹⁰² | 3.75 × 10⁻¹⁰¹ | 4.40 × 10⁻¹⁰¹ |
| Tetragonal TiD₂ | 1.64 × 10⁻¹⁰² | 9.32 × 10⁻¹⁰² | 1.10 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 8.20 × 10⁻¹⁰³ | 4.67 × 10⁻¹⁰² | 5.49 × 10⁻¹⁰² |
| ZrD₂ | 5.96 × 10⁻¹⁰³ | 3.40 × 10⁻¹⁰² | 3.99 × 10⁻¹⁰² |
| Cubic TiD₂ | 4.82 × 10⁻¹⁰³ | 2.75 × 10⁻¹⁰² | 3.23 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.80 × 10⁻¹⁰³ | 1.02 × 10⁻¹⁰² | 1.20 × 10⁻¹⁰² |
| PdD₀.₇₅ | 1.07 × 10⁻¹⁰³ | 6.11 × 10⁻¹⁰³ | 7.18 × 10⁻¹⁰³ |
| YD₂ | 2.89 × 10⁻¹⁰⁷ | 1.65 × 10⁻¹⁰⁶ | 1.93 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 9.77 × 10⁻¹⁰⁸ | 5.57 × 10⁻¹⁰⁷ | 6.54 × 10⁻¹⁰⁷ |

The electronic sampling matters more to the ranking than the tensor variations. A coarser grid for expanded PdD predicts much larger gains. The [direct electronic paths](../inner/README.md) still have limited accuracy, especially in the exponentially small tail of the relative wave. The result does not establish the optimal material.

## Energy budget for TiD₁.₅

The two pulses drive sites 8 and 9 at 300 K with 0° relative phase. The observation interval is 406.1 fs. All values are per pair. Fractions of an event represent an expectation over repetitions.

| Quantity | Result |
| --- | ---: |
| Positive work into the pair | 0.01154 eV |
| Expected reactions in the same time without driving | 9.23 × 10⁻¹¹² |
| Expected proton plus triton outcomes with driving | 8.23 × 10⁻¹¹⁰ |
| Expected neutron plus helium-3 outcomes with driving | 7.12 × 10⁻¹¹⁰ |
| Total expected reactions with driving | 1.53 × 10⁻¹⁰⁹ |
| Expected primary fusion energy | 5.61 × 10⁻¹⁰³ eV |
| Gain after subtracting the undriven contribution | 4.83 × 10⁻¹⁰¹ |
| Gain if all negative drive work is recovered | 4.86 × 10⁻¹⁰¹ |

Driving increases the predicted reaction count by a factor of 166. The full output is still negligible compared with the drive work. The gross gain is $Q=(N_p E_p+N_n E_n)/W_+$, where the calculated cluster energy releases are 3.994 and 3.258 MeV. Increasing the nuclear transfer probability helps only the very small fraction of the wave that reaches nuclear distances.

## Search and checks

The [crystal replay](../../docs/tensor_replay.md) used 45 electronic paths with four potential choices, 40 vibrational levels and four drive phases. The [local energy table](levels.csv) contains 7,200 level solutions spanning 36.13–46.94 eV. These are matching energies in the screened potential. The [360 thermal calculations](thermal.csv) give undriven rates at 100 and 300 K. They do not define an energy return on a drive.

| Selection | Largest gross gain |
| --- | ---: |
| 156 direct cases on preferred electronic grids | 4.86 × 10⁻¹⁰¹ |
| 180 direct cases including coarser palladium grids | 1.08 × 10⁻⁸⁹ |
| [All 720 cases](driven.csv) including the potential controls | 2.50 × 10⁻⁸⁹ |
| [Higher-resolution repeats](refinement.csv) of 40 direct cases | 1.09 × 10⁻⁸⁹ |
| [All 2,880 tensor variations](variations.csv) on direct paths, singlet fixed | 1.20 × 10⁻⁸⁹ |

The most favorable control in the 720 runs uses PdD and the `join040` potential with an outer grid index of 2. Across all 720 runs, subtracting passive fusion gave a maximum positive incremental gain of 4.86 × 10⁻⁹⁴. Even assuming cost-free spin preparation at fixed exterior motion, the best pure spin-quintet gain was 3.83 × 10⁻⁸⁹ and the best pure singlet gain was 3.36 × 10⁻⁸⁹.

- **Interaction range.** At the leading TiD₁.₅ settings the tensor cutoffs 1.0 and 1.6 fm⁻¹ give gains of 3.99 × 10⁻¹⁰¹ and 5.37 × 10⁻¹⁰¹ after separate fits to the same deuteron mixing. Moving the measured mixing ratio to its quoted lower and upper endpoints gives 4.73 × 10⁻¹⁰¹ and 4.99 × 10⁻¹⁰¹. These checks do not yield a confidence interval.
- **Resolution.** The [nuclear variations](scattering/convergence.csv) change the internal and radial basis sizes, compact configurations, projection, channel radius, tensor parameters and norm cut. For all direct trajectories the 32 and 48 fm radius checks change the combined gain by at most a factor of 1.00050. Refining the crystal motion to 64 levels, half the radial step and four times the nominal time resolution changes the gain by at most a factor of 1.00915 in the repeats. Maximum absolute energy imbalance on the standard runs is 1.91 × 10⁻¹⁷ eV.
- **Flux.** The largest difference between forward loss and outgoing current is 2.03 × 10⁻²⁰ fm⁻¹. The maximum relative error over the withheld energy midpoints in all response tables is 3.84 × 10⁻⁹. These checks test implementation and interpolation, independent of the physical completeness of the interaction.
- **Changing the nuclear response.** For a passive matching surface with nonnegative real logarithmic derivative and the same exterior normalization, the [conditional gain ceiling](../../docs/exterior.md) is at most 1.73 × 10⁻⁶⁴ across the standard cases. The [separate finite-time calculation](../../docs/window_bound.md) considers arbitrary interior dynamics below 50 fm with the same initial subspace, drive schedule, bath operations and reference work. Its numerical ceiling is at most 1.41 × 10⁻⁴⁴ even in the refined windows. Neither comparison covers new exterior potentials, other preparations or arbitrarily long observation times.

## Free-beam comparison

These are unpolarized astrophysical S factors in keV b. They check the scale of the nuclear calculation and do not calibrate the crystal rates.

| Threshold contribution | Proton branch | Neutron branch |
| --- | ---: | ---: |
| Central singlet | 6.70 | 5.09 |
| Quintet to spin-zero D wave | 7.78 | 6.53 |
| Quintet to spin-one D wave | 28.15 | 25.22 |
| Combined incident S waves | 42.63 | 36.84 |
| [Viviani et al., full chiral calculation](https://arxiv.org/pdf/2207.01433#page=4) | 50.8 ± 1.9 | 51.0 ± 1.4 |

At 1 keV center-of-mass energy, the [direct beam calculation](scattering/beam.csv) gives 7.76 and 28.09 keV b for proton production in the two tensor channels. [Arai et al., Fig. 4b](https://doi.org/10.1088/1742-6596/436/1/012024) show approximately 8 and 27 keV b with the AV8′ interaction. The agreement of these two components does not validate the total. Compared with the more complete chiral threshold prediction, our two S-wave sums are about 16% and 28% lower. Neither discrepancy can bridge the many orders of magnitude between the simulated return and 1.

[Calculation and reproduction](../../docs/tensor.md) · [Column definitions](../../docs/tensor_replay.md) · [Summary data](summary.json) · [Tests](../../tests/test_tensor_replay.py)
