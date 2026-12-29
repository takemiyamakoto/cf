# Crystal fusion rates with virtual breakup

**None of the ten crystals reached energy break-even.** The largest gross gain on the finest available electronic grids was **8.12 × 10⁻¹⁰¹**. The ratio $Q$ credits the full energy of both primary fusion branches, including the energy carried by neutrons, and divides by positive work delivered to the pair. Break-even requires $Q=1$. The calculation omits the costs of preparing the material, cooling it and converting energy.

The compact four-body basis passed the three-step stability test for all ten crystals. The internal cluster grids, closed-channel widths on the larger grid and the radial interface still affect the answer. **A converged absolute reaction rate is unresolved for every crystal.**

![Fusion gain for the ten leading drives as the compact basis grows, with the largest percentage changes across all 180 direct drives](stability.png)

## Results by crystal

For each structure we chose the [drive with the highest gain](expanded/leaders.csv) among direct potentials on the finest available electronic mesh for each bond and strain. The mean rate is the expected number of events per pair, including the undriven background, divided by the duration of that drive. The last column compares the same drive and electronic inputs at two compact basis sizes. The small spread in relative changes reflects the common nuclear solution sampled over a narrow energy range.

| Crystal | Mean driven rate per pair, s⁻¹ | Gross gain at 1,600 | Rate change, 1,408 to 1,600 |
| --- | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 6.26 × 10⁻⁹⁷ | 8.12 × 10⁻¹⁰¹ | +0.094% |
| PdD | 1.24 × 10⁻⁹⁸ | 7.36 × 10⁻¹⁰¹ | +0.094% |
| Tetragonal TiD₂ | 1.58 × 10⁻⁹⁷ | 1.83 × 10⁻¹⁰¹ | +0.094% |
| TiD₁.₅, order 2 | 7.62 × 10⁻⁹⁸ | 9.17 × 10⁻¹⁰² | +0.094% |
| ZrD₂ | 5.64 × 10⁻⁹⁸ | 6.67 × 10⁻¹⁰² | +0.094% |
| Cubic TiD₂ | 4.55 × 10⁻⁹⁸ | 5.39 × 10⁻¹⁰² | +0.094% |
| TiD₁.₅, order 3 | 1.75 × 10⁻⁹⁸ | 2.01 × 10⁻¹⁰² | +0.094% |
| PdD₀.₇₅ | 3.02 × 10⁻¹⁰⁰ | 1.20 × 10⁻¹⁰² | +0.094% |
| YD₂ | 5.79 × 10⁻¹⁰³ | 3.23 × 10⁻¹⁰⁶ | +0.094% |
| ZrD₁.₅ | 8.48 × 10⁻¹⁰³ | 1.09 × 10⁻¹⁰⁶ | +0.094% |

The leading case has two adjacent vacancies in TiD₁.₅, 2% expansion and sites 8 and 9 driven in phase at 300 K. The drive supplies **0.01154 eV** in 406.1 fs. The model predicts **2.54 × 10⁻¹⁰⁹ events per pair** in this time. Of these, 1.21 × 10⁻¹⁰⁹ yield a proton and triton and 1.34 × 10⁻¹⁰⁹ yield a neutron and helium-3. The two calculated energy releases are 4.066 and 3.338 MeV. The expected output is **9.37 × 10⁻¹⁰³ eV**. Counting only the increase above the undriven background gives $Q=8.07\times10^{-101}$.

### Which cases were tested?

We kept the [electronic potentials](../inner/README.md), the vibrational motion and the drive schedule fixed. The [replay](../../docs/extended_replay.md) recomputes the coupled nuclear boundary response, barrier matching and coherent partial currents at each local energy. This separation assumes that fusion loss has negligible influence on the motion.

| Set | Calculations | Largest gross gain |
| --- | ---: | ---: |
| Direct potentials, finest grids available | 156 | 8.12 × 10⁻¹⁰¹ |
| Direct potentials, all grids | 180 | 1.81 × 10⁻⁸⁹ |
| [All standard settings including alternative potentials](expanded/driven.csv) | 720 | 4.18 × 10⁻⁸⁹ |
| [Refined vibrational calculations](expanded/refinement.csv) | 40 | 1.83 × 10⁻⁸⁹ |
| [44 nuclear solutions on the 180 direct drives](expanded/variations.csv) | 7,920 | 1.81 × 10⁻⁸⁹ |

The sets overlap. The much higher values on the coarser electronic mesh come from expanded PdD. Refining the vibrational calculation at fixed electronic input changed the checked gains by less than 0.004 decades. Electronic grid sensitivity limits confidence in the ranking. The [summary](expanded/summary.json) gives the full drive parameters at each maximum.

## How much did virtual breakup change the rate?

To isolate this effect we compared two [nuclear solutions](expanded/scattering/convergence.csv) at 448 compact functions per block on the smaller internal grid. Both use the same interaction, cluster ground states, open radial functions and matching radius. The first (`excitations0`) has no excited cluster products. The second (`compact_control448`) adds every pseudostate on this grid with ten relative widths.

Adding these channels raised the event rate by **16.22%** for all [180 direct drives](expanded/variations.csv) and all [90 equilibrium settings](expanded/thermal_variations.csv), rounded to two decimals. The gross gain rose by **16.29%**. The two product branches carry different energies and their rates changed by different amounts. This comparison isolates the effect in the smaller finite basis. Its percentage need not carry over to a complete continuum.

## Which rate tests passed?

Each drive must change by less than 1% in event rate, gross gain and both spin contributions to gain at **each of the last three increases**. For undriven pairs we apply the same criterion to the total, both branches and six partial rates across all direct paths at 100 and 300 K. The thermal comparison covers [3,960 settings](expanded/thermal_variations.csv). Each row below varies one choice, with the other inputs held fixed for that series.

| Series | Last increase | Largest driven rate change on last step | Largest driven change over three steps | Drives passing | Largest thermal change over three steps | Crystals passing thermal test |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Compact four-body functions, large clusters | 1408 → 1600 | 0.094% | 0.182% | 180/180 | 0.293% | 10/10 |
| Compact four-body functions, smaller clusters | 1408 → 1600 | 0.076% | 0.253% | 180/180 | 0.307% | 10/10 |
| Excitation tiers, smaller clusters | 31 → 35 | 0.021% | 0.081% | 180/180 | 0.130% | 10/10 |
| Closed widths, smaller clusters | 9 → 10 | 0.056% | 0.104% | 180/180 | 0.122% | 10/10 |
| Open Gaussian widths, smaller clusters | 19 → 20 | 0.032% | 0.229% | 180/180 | 0.763% | 10/10 |
| Interface radius in fm, smaller clusters | 25 → 26 | 1.288% | 2.238% | 0/180 | 2.278% | 0/10 |
| Closed widths, large clusters | 6 → 7 | 0.064% | 5.959% | 0/180 | 6.853% | 0/10 |
| Deuteron and trimer grids | 6, 4² → 7, 5² | 2.093% | 12.166% | 0/180 | 15.042% | 0/10 |

The large grid uses seven deuteron scales and a 5 × 5 trimer grid. The smaller one uses five and 3 × 3. The main compact series uses six closed widths, with a separate ten-width control on the smaller grid. The tests for the other parameters use 448 compact functions per block. The independently optimized internal grids are non-nested. Changing grids also changes the cluster binding energies. Differences from the [previous bound-cluster calculation](../resolved/README.md) include changes to the radial matching and basis as well as the addition of virtual breakup.

The large-grid spin-two overlap matrix lost positive definiteness at eight, nine and ten closed widths. We excluded those trials. Seven widths passed the overlap check at 448 functions, but the three-step stability test still failed. Increasing only the number of compact functions cannot fix those failures.

[Each crystal](crystals.csv) · [Each driven step](steps.csv) · [Individual comparisons](comparison.csv) · [Undriven steps](expanded/thermal_steps.csv) · [Basis definitions](expanded/scattering/sequence.csv)

## What the higher precision establishes

The main scattering systems have dimensions 5,129 and 9,595. The [overlap condition estimates](expanded/scattering/metric.csv) give reciprocal condition numbers of 1.16 × 10⁻¹⁶ and 3.59 × 10⁻¹⁷. The [pivoted factorization](../../docs/signature.md) retains both signs of the shifted Hamiltonian. With [two-word iterative corrections](../../docs/precision.md), the [relative residuals](expanded/scattering/diagnostics.csv) at 40 eV fell from 6.72 × 10⁻¹² and 1.58 × 10⁻¹¹ to 1.09 × 10⁻²³ and 4.13 × 10⁻²¹. The small boundary inverse uses 50 decimal digits.

[Independent solves](expanded/scattering/endpoints.csv) at 0 and 100 eV reproduced the main boundary derivative matrices to relative error below 8.02 × 10⁻¹⁶. In one [rounding experiment](expanded/scattering/rounding.csv), moving each nonzero Hamiltonian and overlap entry by one representable step changed the partial currents by at most 1.25 × 10⁻⁹ in relative terms. The two checks share the same double-precision integrals. They provide no worst-case error guarantee for those integrals or the physics.

## Limits of the reaction model

The [finite excitation calculation](../../docs/continuum.md) keeps all 14 deuteron states and all 100 states each for the triton and helium-3 within the selected S and D waves. The unbound states represent virtual breakup of one or both clusters. At the tested energies real breakup is energetically closed. The lowest added threshold is 2.852 MeV above the incoming pair, compared with a 2.224 MeV onset in the model. The continuum resolution is incomplete. Odd-parity cluster excitations, spin-singlet two-nucleon continua and a separate two-proton plus two-neutron partition remain absent.

The [zero-energy astrophysical factors](expanded/scattering/convergence.csv) are 62.47 keV b for the proton branch and 69.20 keV b for the neutron branch. They exceed the central values of [Viviani et al., page 4](https://arxiv.org/pdf/2207.01433#page=4), 50.8 ± 1.9 and 51.0 ± 1.4 keV b, by about 23% and 36%. The model uses fitted nuclear interactions with the tensor coupling iterated in the selected space. These discrepancies limit confidence in the absolute normalization.

## Why the energy conclusion is stronger than the rate estimate

Very little of the crystal wavefunction reaches nuclear distances. The [finite-time calculation](../../docs/window_bound.md) allows arbitrary unitary interactions inside 50 fm under the same exterior motion, initial subspace, bath, pulse schedule and work budget. We [checked](../../tests/test_continuum_archive.py) all 760 standard and refined settings against the [previously calculated budgets](../coupled/window_bound.csv).

Crediting at most one event per pair and up to 4.1 MeV, the highest numerical ceilings are **6.27 × 10⁻⁵¹** for the standard settings and **1.41 × 10⁻⁴⁴** for the refined ones. The small wavefunction tails have no certified error bounds. This conclusion is conditional on the electronic and dynamical model and the tested drives.

[Scattering method and reproduction commands](../../docs/expanded.md#scans-and-reproduction) · [Crystal replay](../../docs/extended_replay.md) · [Thermal checks](../../docs/thermal_stability.md)
