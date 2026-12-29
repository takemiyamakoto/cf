# Repeated tensor interactions in ten crystals

**None of the ten structures reached break-even.** For the strongest pair on the preferred electronic grids, iterating the previous transition increased the modeled total return by **90.4×**. Refitting the forces and enlarging the channel space gave **18.6×** the first-order return. Even this latter value is only **9.04 × 10⁻¹⁰⁰** units of primary fusion energy per unit of positive drive work. Break-even requires 1.

**The absolute rates are unreliable.** Increasing the nuclear basis changes the rates substantially, and the reference calculation overpredicts a published free-space benchmark by about a factor of 14. The gain ratios describe changes in the simulator. They cannot be interpreted as experimentally achievable enhancements. An independent check on [how much of the wave can reach the nuclear region](#what-if-the-nuclear-model-is-wrong) also falls far below break-even under the same exterior and drive assumptions.

![Energy gain by crystal for first-order, fixed and refitted tensor calculations](gains.png)

## What was calculated

Every comparison uses the same [electronic paths](../inner/README.md), crystal motion and drive work. The nuclear interaction is common to every material. For each vibrational level we solve the nuclear scattering problem at its local energy, match the wave to the screened crystal barrier, and use the driven state's populations and phases to calculate the outgoing flux. The six product currents count proton–triton and neutron–helium-3 outcomes.

- **First order** uses the [earlier result](../tensor/README.md), which allowed a single tensor transition in the reaction amplitude.
- **Fixed inputs** keeps the old channels, force strengths, thresholds and spin-zero result. It couples each spin-two entrance to the original D waves in both directions and solves the full matrix. This [comparison](fixed/summary.json) isolates the effect of repeated transitions. The old parameters were calibrated at first order.
- **Refitted** solves the coupled S and D waves of the [deuteron](../../docs/coupled_nn.md) and the three-nucleon bound states. In the [four-nucleon problem](../../docs/coupled.md) it includes coupling among D waves, additional spin-two D waves, and tensor feedback in both entrance spin sectors. All retained couplings are iterated to all orders. The previous amplitudes are replaced in full.

The last calculation uses effective forces with empirical binding and mixing inputs. We introduced a real, spin-independent Gaussian four-nucleon term of range 2 fm to correct excessive helium-4 binding. The archives include runs without this term and at a different range. No D–D fusion probability enters the fits. The separated clusters retain only the scalar projections of their internal states, with a correction to restore the bound-state thresholds. Relative D waves and compact four-body D waves are included. This is an approximate microscopic calculation with an uncontrolled channel truncation.

## Results for each crystal

For each bond and strain we took the finest available outer electronic grid, then selected each structure's best direct-potential drive. These [ten settings](comparison_leaders.csv) maximize the return in all three models. Each number is a gain. The last column is already included in the refitted total.

| Structure | First order | Fixed inputs | Refitted | Spin-2 part of refitted gain |
| --- | ---: | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 4.86 × 10⁻¹⁰¹ | 4.39 × 10⁻⁹⁹ | 9.04 × 10⁻¹⁰⁰ | 7.56 × 10⁻¹⁰⁰ |
| PdD | 4.40 × 10⁻¹⁰¹ | 3.98 × 10⁻⁹⁹ | 8.19 × 10⁻¹⁰⁰ | 6.85 × 10⁻¹⁰⁰ |
| Tetragonal TiD₂ | 1.10 × 10⁻¹⁰¹ | 9.90 × 10⁻¹⁰⁰ | 2.04 × 10⁻¹⁰⁰ | 1.70 × 10⁻¹⁰⁰ |
| TiD₁.₅, order 2 | 5.49 × 10⁻¹⁰² | 4.96 × 10⁻¹⁰⁰ | 1.02 × 10⁻¹⁰⁰ | 8.54 × 10⁻¹⁰¹ |
| ZrD₂ | 3.99 × 10⁻¹⁰² | 3.61 × 10⁻¹⁰⁰ | 7.43 × 10⁻¹⁰¹ | 6.21 × 10⁻¹⁰¹ |
| Cubic TiD₂ | 3.23 × 10⁻¹⁰² | 2.92 × 10⁻¹⁰⁰ | 6.01 × 10⁻¹⁰¹ | 5.02 × 10⁻¹⁰¹ |
| TiD₁.₅, order 3 | 1.20 × 10⁻¹⁰² | 1.09 × 10⁻¹⁰⁰ | 2.24 × 10⁻¹⁰¹ | 1.87 × 10⁻¹⁰¹ |
| PdD₀.₇₅ | 7.18 × 10⁻¹⁰³ | 6.49 × 10⁻¹⁰¹ | 1.34 × 10⁻¹⁰¹ | 1.12 × 10⁻¹⁰¹ |
| YD₂ | 1.93 × 10⁻¹⁰⁶ | 1.75 × 10⁻¹⁰⁴ | 3.60 × 10⁻¹⁰⁵ | 3.01 × 10⁻¹⁰⁵ |
| ZrD₁.₅ | 6.54 × 10⁻¹⁰⁷ | 5.91 × 10⁻¹⁰⁵ | 1.22 × 10⁻¹⁰⁵ | 1.02 × 10⁻¹⁰⁵ |

The [matched table](comparison.csv) compares all 720 settings. It checks for identical crystal and drive keys, matching work and the unchanged singlet response in the fixed-input run. The columns prefixed `coupled_` use the `primary` refitted solution. The separate `refit` row in the [nuclear scan](scattering/convergence.csv) adds the neutron–proton triplet scattering length as an input.

## Leading energy budget

The leading TiD₁.₅ pair occupies sites 8 and 9 at 2% expansion. The two pulses are in phase at 300 K. The observation lasts 406.1 fs. Values below are expectations per pair in the [primary run](summary.json). The modeled releases are 4.03085 and 3.30303 MeV per proton and neutron event respectively.

| Quantity | Result |
| --- | ---: |
| Positive work supplied to the pair | 0.01154 eV |
| Proton plus triton events | 1.46 × 10⁻¹⁰⁸ |
| Neutron plus helium-3 events | 1.38 × 10⁻¹⁰⁸ |
| Total events without driving over the same interval | 1.71 × 10⁻¹¹⁰ |
| Gross primary energy released | 1.04 × 10⁻¹⁰¹ eV |
| Spin-zero contribution to gain | 1.48 × 10⁻¹⁰⁰ |
| Spin-two contribution to gain | 7.56 × 10⁻¹⁰⁰ |
| Gain after subtracting undriven events | 8.99 × 10⁻¹⁰⁰ |

The spin-two entrance contributes 83.6% of the gross return. The calculation uses statistical weights of 1/9 and 5/9 for the two incident S waves. Assigning all of the incident population to the quintet would give at most 1.36 × 10⁻⁹⁹ on the preferred grids. These estimates credit every unit of fusion energy, including neutron energy, and charge only positive work delivered to the pair. Equipment losses and the cost of preparing the crystal would lower the return.

## Sensitivity and checks

Each primary run used 45 electronic paths, four potential choices, 40 levels and four phases. The [7,200 level solutions](levels.csv) cover local matching energies from 36.13 to 46.94 eV. The [360 thermal rates](thermal.csv) use 100 and 300 K. They have no drive-work denominator. The [crystal replay](../../docs/coupled_replay.md) assumes that the nuclear losses are too small to change the driven crystal trajectory. For this archive we reused identical propagated density matrices for unchanged spectra and pulse inputs and recomputed the nuclear matching, losses and energy budgets. The reproduction commands can calculate the trajectories from scratch.

| Set of drives | Cases | Largest fixed-input gain | Largest refitted gain |
| --- | ---: | ---: | ---: |
| Direct paths, finest available outer grids | 156 | 4.39 × 10⁻⁹⁹ | 9.04 × 10⁻¹⁰⁰ |
| Direct paths, all outer grids | 180 | 9.79 × 10⁻⁸⁸ | 2.02 × 10⁻⁸⁸ |
| [All potentials and grids](driven.csv) | 720 | 2.26 × 10⁻⁸⁷ | 4.66 × 10⁻⁸⁸ |
| [Selected finer vibrational calculations](refinement.csv) | 40 | 9.88 × 10⁻⁸⁸ | 2.03 × 10⁻⁸⁸ |

The large increases on including all grids come from expanded PdD on the coarse outer electronic mesh. Refining the vibrational solution at fixed electronic input changes the tested gains by less than 0.004 decades. This check leaves the uncertainty in electronic sampling unresolved. The ranking of materials is provisional.

The [2,880 direct sensitivity cases](variations.csv) combine 16 nuclear settings with 180 drives. The largest gain was **2.19 × 10⁻⁸⁷** on coarse PdD with D-to-D tensor elements switched off (`sd_only`). That diagnostic retains repeated S-to-D transitions. None of the settings broke even.

### Nuclear accuracy

The calculated helium-4 binding without the extra term is 39.83 MeV. Fitting the four-body strength to 28.30 MeV gives 49.84 MeV for the chosen range. The model also gives 7.752 MeV for helium-3 after fitting the triton at 8.48 MeV. The S factors below remove the leading Coulomb suppression of the free-beam cross section. This diagnostic is independent of the crystal simulation.

| Model | Proton S(0), keV b | Neutron S(0), keV b |
| --- | ---: | ---: |
| [Earlier first order](../tensor/README.md) | 42.63 | 36.84 |
| Smaller coupled basis | 154.23 | 176.98 |
| Primary coupled basis | 754.45 | 713.62 |
| Larger coupled basis | 8456.40 | 6809.22 |
| Primary without four-body force | 1205.59 | 1124.61 |
| Primary with a 2.6 fm four-body range | 434.38 | 468.33 |
| Softer tensor regulator | 52.82 | 52.76 |
| [Viviani et al., chiral calculation](https://arxiv.org/pdf/2207.01433#page=4) | 50.8 ± 1.9 | 51.0 ± 1.4 |

The [fixed-input solution at 1 eV](fixed/scattering/beam.csv) gives 3972.70 and 3174.93 keV b. The [refitted primary at 1 eV](scattering/beam.csv) gives 754.46 and 713.63 keV b. The softer regulator happens to be close to the published calculation. The basis dependence prevents using that agreement to infer accuracy. The primary choice has no claim to better physical accuracy than the other settings.

The [scattering checks](../../tests/test_coupled.py) include recovery of the first-order limit at weak coupling, agreement with a direct complex linear solve and flux conservation. The largest absolute current mismatch across the threshold scans is below 2 × 10⁻¹⁸ fm⁻¹. These are numerical checks of a specified Hamiltonian. Establishing a reliable absolute rate requires convergence with the internal cluster waves, interaction and scattering basis.

## What if the nuclear model is wrong?

An independent [finite-time bound](../../docs/window_bound.md) allows arbitrary unitary reaction dynamics confined inside 50 fm, including a resonance. It keeps the same exterior, initial crystal subspace, bath and pulse schedule, and archived work budget. It credits at most 4.1 MeV per pair and imposes no spin penalty. The [numerical ceilings](window_bound.csv) reached at most **6.27 × 10⁻⁵¹** for the 720 standard settings and **1.41 × 10⁻⁴⁴** for the 40 refined settings. The larger refined ceiling reflects a different retained state space and time discretization. Neither number is a predicted gain.

The reason for the shortfall is the very small amplitude at nuclear distances. Improving the reaction probability after arrival cannot compensate for it in this model. The numerical bounds use estimated wavefunction tails without certified errors. They do not cover changes to the outer potential, preparation, drive protocol or work budget.

## Reproduction

See the [complete rebuild](../../docs/coupled.md#reproduction) for the nuclear matrices, crystal calculations, independent bound and figure. The paired archives contain the real eigenvalues and channel surface amplitudes for both spin sectors. The [fixed-input tables](fixed/) and [earlier tables](../tensor/) remain separate for comparison.
