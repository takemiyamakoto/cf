# Higher-precision nuclear integrals and crystal fusion rates

**No crystal reached energy break-even.** On the finest available electronic grids, the main calculation returned **7.88 × 10⁻¹⁰¹** units of primary fusion energy per unit of positive drive work in the best case. The largest accepted calculation with more internal cluster states gave **7.90 × 10⁻¹⁰¹** for the same configuration. Break-even requires a ratio $Q=1$.

**The absolute rates remain unconverged for all ten crystals.** We recovered the previously rejected closed-channel widths. The internal cluster states and the radial matching procedure still change the answer beyond the 1% tolerance.

![Largest driven and thermal changes in eight nuclear scans relative to the one percent threshold](sensitivity.png)

## The best drive for each crystal

We selected the [highest gross gain](expanded/leaders.csv) for each crystal after choosing the finest available electronic grid for each bond and strain. Rates are the total expected events per pair divided by that drive's duration. They include the undriven background. The last column holds the drive, electronic inputs, internal states and join radius fixed. The fractional changes are similar because the same nuclear response is sampled over a narrow energy range in each crystal.

| Crystal | Mean driven rate per pair, s⁻¹ | Gross gain at 1,792 | Rate change, 1,600 to 1,792 |
| --- | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 6.08 × 10⁻⁹⁷ | 7.88 × 10⁻¹⁰¹ | +0.014% |
| PdD | 1.21 × 10⁻⁹⁸ | 7.14 × 10⁻¹⁰¹ | +0.014% |
| Tetragonal TiD₂ | 1.54 × 10⁻⁹⁷ | 1.78 × 10⁻¹⁰¹ | +0.014% |
| TiD₁.₅, order 2 | 7.40 × 10⁻⁹⁸ | 8.90 × 10⁻¹⁰² | +0.014% |
| ZrD₂ | 5.47 × 10⁻⁹⁸ | 6.47 × 10⁻¹⁰² | +0.014% |
| Cubic TiD₂ | 4.42 × 10⁻⁹⁸ | 5.23 × 10⁻¹⁰² | +0.014% |
| TiD₁.₅, order 3 | 1.70 × 10⁻⁹⁸ | 1.95 × 10⁻¹⁰² | +0.014% |
| PdD₀.₇₅ | 2.93 × 10⁻¹⁰⁰ | 1.16 × 10⁻¹⁰² | +0.014% |
| YD₂ | 5.62 × 10⁻¹⁰³ | 3.13 × 10⁻¹⁰⁶ | +0.014% |
| ZrD₁.₅ | 8.23 × 10⁻¹⁰³ | 1.06 × 10⁻¹⁰⁶ | +0.014% |

The leading configuration has adjacent vacancies in TiD₁.₅, 2% expansion and sites 8 and 9 driven in phase at 300 K. The drive supplies **0.01154 eV per pair** over 406.1 fs. The simulation predicts 1.164 × 10⁻¹⁰⁹ proton–triton events and 1.305 × 10⁻¹⁰⁹ neutron–helium-3 events per pair. Crediting the full calculated releases of 4.066 and 3.338 MeV gives **9.09 × 10⁻¹⁰³ eV** of expected output. Counting only the increase above the undriven background gives $Q=7.83\times10^{-101}$. The accounting includes neutron energy and omits preparation, cooling and conversion costs.

We reused the [electronic potentials](../inner/README.md), motion and pulse schedule. The [replay](../../docs/extended_replay.md) recomputes nuclear matching and coherent reaction currents at the local energies of each pair. It assumes fusion loss does not appreciably alter the driven motion.

| Overlapping sets of calculations | Count | Largest gross gain |
| --- | ---: | ---: |
| Direct potentials, finest available grids | 156 | 7.88 × 10⁻¹⁰¹ |
| Direct potentials, all grids | 180 | 1.76 × 10⁻⁸⁹ |
| [Standard settings including alternative potentials](expanded/driven.csv) | 720 | 4.06 × 10⁻⁸⁹ |
| [Refined vibrational calculations](expanded/refinement.csv) | 40 | 1.77 × 10⁻⁸⁹ |
| [56 nuclear solutions on all direct drives](expanded/variations.csv) | 10,080 | 1.79 × 10⁻⁸⁹ |

The larger gains on coarse grids come from expanded PdD. The [summary](expanded/summary.json) gives the maxima and drive parameters. Refining the vibrational calculation at fixed electronic input changed the checked gains by less than 0.004 decades. The electronic grid sensitivity limits the reliability of the ranking.

## Which convergence tests passed?

Each of the last three increases must change each tested quantity by less than 1%. Driven tests include total event count, gross gain and both spin contributions to gain. Thermal tests include the total, both branches and all six partial rates at 100 and 300 K, for [5,040 calculations](expanded/thermal_variations.csv). A pass applies to a single sequence with its other inputs held fixed.

| Parameter | Last step | Largest driven rate change on last step | Largest driven change over three steps | Drives passing | Largest thermal change over three steps | Crystals passing thermal test |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Compact functions per block | 1,600 → 1,792 | 0.0141% | 0.238% | 180/180 | 0.256% | 10/10 |
| Closed-channel widths | 9 → 10 | 0.0146% | 0.078% | 180/180 | 0.301% | 10/10 |
| Extra compact functions on largest grid, pivot cutoff | 10⁻⁹ → 10⁻¹⁰ | 0.00175% | 0.00787% | 180/180 | 0.0764% | 10/10 |
| Internal states of deuteron and each trimer | 18, 108 → 20, 112 | 2.090% | 4.770% | 0/180 | 4.793% | 0/10 |
| Open widths at 26 fm | 16 → 17 | 0.116% | 66.246% | 0/180 | 92.429% | 0/10 |
| Open widths at 28 fm | 18 → 19 | 0.00091% | 0.792% | 180/180 | 1.130% | 0/10 |
| Join radius with 15 open widths | 29 → 30 fm | 12.216% | 17.495% | 0/180 | 20.828% | 0/10 |
| Join radius with 19 open widths | 37 → 38 fm | 20.572% | 49.573% | 0/180 | 73.934% | 0/10 |

The primary sequence keeps all 14 deuteron states and 100 states of each trimer, ten closed widths and 15 open widths at a 26 fm join. The width, internal and radius tests use 448 compact functions per block. At 26 fm the last two open-width increases passed individually, but 14 to 15 failed and the 18-width overlap became indefinite. Even a shift of the join from 26 to 27 fm changed total rates by up to 3.39% at 15 widths. Increasing the radius leaves more of the outgoing wave to be represented by the finite Gaussian basis. The 38 fm trial deliberately stresses that approximation.

[Driven stability](stability.csv) · [By crystal](crystals.csv) · [Each step](steps.csv) · [Each drive](comparison.csv) · [Thermal steps](expanded/thermal_steps.csv) · [Basis definitions](expanded/scattering/sequence.csv)

![Gross energy gain for each crystal and changes over four increases in the compact basis](stability.png)

## Overlap failures and recovery

The original spin-two overlap failed at eight, nine and ten closed-channel widths. Higher precision alone left those failures in place. The uncut microscopic form passed. At ten widths, the [minimum relative norm](expanded/scattering/margins.csv) after the 24 fm radial correction was −0.000716. At 26 fm it rose to +0.002398. Both spins then passed the overlap and shifted-energy checks for all three width sets. The primary systems have dimensions **6,721 and 12,363** with no compact functions removed.

We also enlarged the [internal states](expanded/scattering/clusters.csv) to 20 and 112 while proposing all 1,792 compact functions per angular block. The [combined spaces](expanded/scattering/joint.csv) failed at pivots 6,288 of 8,011 and 12,550 of 13,893. We retained every cluster product and the first 448 compact functions per block. [Pivoted Cholesky](../../docs/integrals.md#combining-the-two-largest-spaces) selected additional functions using only the overlap. The largest accepted spaces kept 2,204 of 2,688 extra functions in spin zero and 5,188 of 5,376 in spin two. Their dimensions were **7,527 and 13,705**. The stable cutoff scan measures sensitivity within these selected spaces. It leaves the failed full spaces unresolved.

## Precision and model limits

On the smaller arithmetic control, the [maximum absolute discrepancy](expanded/scattering/precision.csv) from the widest spatial calculation fell from 7.28 × 10⁻¹⁵ to 1.84 × 10⁻¹⁶ in the scaled norm entries and from 1.98 × 10⁻¹² to 5.87 × 10⁻¹⁴ MeV in the scaled Hamiltonian entries. Among 180 direct drives the maximum relative event-rate discrepancy fell from 1.46 × 10⁻⁹ to 5.87 × 10⁻¹⁰. The large runs use [mixed precision](../../docs/integrals.md#which-operations-use-higher-precision). This control has only two successive comparisons and a smaller basis.

The primary [reciprocal condition estimates](expanded/scattering/metric.csv) are 2.19 × 10⁻¹⁷ and 1.25 × 10⁻¹⁷. The selected spin-zero case reaches 6.92 × 10⁻¹⁹. These are below binary64 machine epsilon. Iterative correction reduced the primary [relative residuals](expanded/scattering/diagnostics.csv) to 1.76 × 10⁻²¹ and 2.48 × 10⁻¹⁹. [Independent endpoint solves](expanded/scattering/endpoints.csv) reproduced the boundary derivatives to within 2.50 × 10⁻¹⁵ at 0 and 100 eV. The direct and reduced solvers at 448 functions agreed on partial currents to within 8.84 × 10⁻⁷ across 41 energies. The checks share input matrices and cannot certify their accuracy.

The [threshold factors](expanded/scattering/convergence.csv) in the primary calculation are 60.27 and 67.54 keV b for the proton and neutron branches. The [effective interaction](../../docs/expanded.md#nuclear-inputs) is fitted. The discrete excited states approximate virtual breakup. Even the largest grid places the first excitation at 2.479 MeV compared with a model breakup onset near 2.224 MeV. Odd-parity channels, spin-singlet two-nucleon continua and other partitions remain incomplete. Absolute rates remain model-dependent.

## Energy check independent of the nuclear basis

A separate [finite-time estimate](../../docs/window_bound.md) allows arbitrary unitary nuclear dynamics confined inside 50 fm while retaining the same exterior crystal model, initial subspace, bath, pulse sequence and work budget. We [rechecked](../../tests/test_integral_archive.py) the new results against the [existing budgets](../coupled/window_bound.csv) for all 720 standard and 40 refined settings. With at most one event per pair and up to 4.1 MeV per event, the highest estimated ceilings on $Q$ are **7.87 × 10⁻⁵³** on the finest direct grids, **6.27 × 10⁻⁵¹** across standard settings and **1.41 × 10⁻⁴⁴** in the refined set. The tiny exterior wavefunction tails have no certified error bars. These conclusions apply to the tested model and drives.

[Reproduction commands](../../docs/integrals.md#reproduction) · [Earlier calculation](../continuum/README.md)
