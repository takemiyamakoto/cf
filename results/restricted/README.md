# D–D fusion with a projected cutoff on both cluster separations

**None of the ten crystals reached break-even.** The largest gross gain on the finest available electronic grids was $7.97\times10^{-101}$ in the reference calculation and $1.10\times10^{-100}$ across 72 nuclear solutions. Break-even requires $Q=1$. The largest value across the 720 standard settings for the reference calculation, including coarser grids and alternative potentials, was $4.11\times10^{-89}$.

**The absolute reaction rates remain unconverged.** Varying the internal cluster states now passes the driven test at two reference joins. Some thermal partial rates, the closed channels and the radial treatment still fail. Improving the accuracy of individual overlap integrals did not make the coupled reaction calculation stable.

[Method and reproduction](../../docs/restricted.md) · [All drives](expanded/driven.csv) · [Thermal rates](expanded/thermal.csv) · [Nuclear solutions](expanded/scattering/convergence.csv) · [Convergence by crystal](crystals.csv)

## Energy balance by crystal

The leading setting is TiD₁.₅ with adjacent vacancies, 2% expansion, sites 8 and 9 driven in phase at 300 K. The 406.1 fs pulse supplied **0.01154 eV per pair**. The calculated mean counts were $1.154\times10^{-109}$ proton–triton and $1.351\times10^{-109}$ neutron–helium-3 events per pair. Crediting the full 4.0663 and 3.3380 MeV releases gives an expected **9.20 × 10⁻¹⁰³ eV per pair**. Subtracting the undriven background gives an incremental return of $7.93\times10^{-101}$ per unit of drive energy.

Gross $Q$ includes the background and divides the expected fusion energy by the positive work of the drive. It omits preparation, cooling and conversion losses. The rate is the expected number of events divided by pulse duration. Both reference columns use the [highest-gain drive](expanded/leaders.csv) for each material on the finest direct electronic grid available for each path. The last two columns take the best such drive separately for each nuclear solution, then give the minimum and maximum across all 72. They describe the sampled range. They are not confidence bounds.

| Crystal | Reference rate per pair, s⁻¹ | Reference Q | Lowest best Q | Highest best Q |
| --- | ---: | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 6.17 × 10⁻⁹⁷ | 7.97 × 10⁻¹⁰¹ | 1.24 × 10⁻¹⁰¹ | 1.10 × 10⁻¹⁰⁰ |
| PdD | 1.22 × 10⁻⁹⁸ | 7.23 × 10⁻¹⁰¹ | 1.12 × 10⁻¹⁰¹ | 1.00 × 10⁻¹⁰⁰ |
| Tetragonal TiD₂ | 1.56 × 10⁻⁹⁷ | 1.80 × 10⁻¹⁰¹ | 2.79 × 10⁻¹⁰² | 2.49 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 7.50 × 10⁻⁹⁸ | 9.01 × 10⁻¹⁰² | 1.40 × 10⁻¹⁰² | 1.25 × 10⁻¹⁰¹ |
| ZrD₂ | 5.55 × 10⁻⁹⁸ | 6.55 × 10⁻¹⁰² | 1.02 × 10⁻¹⁰² | 9.08 × 10⁻¹⁰² |
| Cubic TiD₂ | 4.48 × 10⁻⁹⁸ | 5.30 × 10⁻¹⁰² | 8.21 × 10⁻¹⁰³ | 7.34 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.72 × 10⁻⁹⁸ | 1.97 × 10⁻¹⁰² | 3.06 × 10⁻¹⁰³ | 2.73 × 10⁻¹⁰² |
| PdD₀.₇₅ | 2.97 × 10⁻¹⁰⁰ | 1.18 × 10⁻¹⁰² | 1.83 × 10⁻¹⁰³ | 1.63 × 10⁻¹⁰² |
| YD₂ | 5.70 × 10⁻¹⁰³ | 3.17 × 10⁻¹⁰⁶ | 4.92 × 10⁻¹⁰⁷ | 4.40 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 8.35 × 10⁻¹⁰³ | 1.07 × 10⁻¹⁰⁶ | 1.66 × 10⁻¹⁰⁷ | 1.49 × 10⁻¹⁰⁶ |

The [summary](expanded/summary.json) covers 720 standard settings, including 180 direct drives of which 156 use the finest available grid. The maximum over the 180 was $1.78\times10^{-89}$ in expanded PdD. The [40 refined drives](expanded/refinement.csv) reached $1.79\times10^{-89}$. The [12,960 direct comparisons](expanded/variations.csv) across all nuclear solutions and both coarse and fine grids reached $2.46\times10^{-89}$. The large discrepancy between the coarser and finer results is another source of uncertainty.

## Which changes matter?

The [reference](expanded/scattering/primary.npz) uses 26 deuteron states, 136 triton and 136 helium-3 states, nine closed widths and 448 compact functions per block. It keeps 16 open widths in each channel and starts free propagation at 32 fm. The spin-zero and spin-two bases have 6,524 and 9,882 coordinates. Two functions per open channel approximate the exterior part of each radial wave in the microscopic correction. This is the smallest tested projection rank allowing a radius scan down to 28 fm with these widths. The previous [ten-width overlap failure](../paired/expanded/scattering/witness.csv) occurs before this projection.

The table reports the largest absolute percentage change over the last three steps in each series. To pass, **every** monitored observable must change by less than 1% on **each** step. For driven motion these are event count at fixed duration, gross gain and the two spin contributions to gain. Thermal observables include the total, both branches and all six partial rates at 100 and 300 K.

| Quantity varied | Driven rate | Worst driven observable | Worst thermal observable | Drives passing | Crystals passing thermal test |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both cluster bases at 32 fm | 0.122% | 0.496% | 1.725% | 180/180 | 0/10 |
| Trimers alone at 32 fm | 0.039% | 0.091% | 0.108% | 180/180 | 10/10 |
| Both cluster bases at 26 fm | 0.844% | 0.945% | 1.235% | 180/180 | 0/10 |
| Trimers alone at 26 fm | 0.016% | 0.052% | 0.066% | 180/180 | 10/10 |
| Closed widths 6 to 9 | 2.953% | 4.287% | 4.896% | 0/180 | 0/10 |
| Projection ranks 0 to 3 at 32 fm | 8.304% | 22.841% | 25.961% | 0/180 | 0/10 |
| Projection ranks 0 to 3 at 26 fm | 44.951% | 97.969% | 98.573% | 0/180 | 0/10 |
| Common join, 16 widths, uncut correction | 6.917% | 9.710% | 11.695% | 0/180 | 0/10 |
| Common join, 16 widths, rank two | 7.828% | 11.477% | 13.087% | 0/180 | 0/10 |
| Entrance join alone, rank two | 3.216% | 3.225% | 3.370% | 0/180 | 0/10 |
| Exit join alone, rank two | 4.780% | 8.571% | 10.288% | 0/180 | 0/10 |

The joint cluster sequence grows from 20 to 26 deuteron states and 112 to 124 states per trimer. The trimer-only sequence then reaches 136 states with the deuteron fixed. Both sequences reuse the [same underlying spectra](../paired/expanded/scattering/spectra.csv). In the open-width test at 36 fm, only sizes 15, 16 and 17 passed both spin checks at rank two. This gives two increments, too few for the three-step test.

[All 16 series](stability.csv) · [Individual changes](steps.csv) · [6,480 thermal calculations](expanded/thermal_variations.csv) · [Thermal checks](expanded/thermal_steps.csv) · [Case manifest](expanded/scattering/sequence.csv)

## Why a better overlap can still give unreliable rates

![Maximum scalar overlap errors, accepted configurations at each rank and the variation of the fusion S factor with radius](projection.png)

In one diffuse D–D basis function, imposing both radial cuts at 26 fm changed the direct-only result of 0.13278 to 0.09738. The [independent scalar calculation](../../docs/restricted_overlap.md) checks 12 individual matrix elements. At rank 18 the worst absolute error was $1.06\times10^{-5}$, down from 0.03539 with exchange left uncut. Yet **all 208 rank-18 configurations failed the shifted-energy test** even though all passed the overlap test. The [full screen](expanded/scattering/screen.csv) records all 3,328 spin-specific attempts across eight ranks. Just 208 of 1,664 configurations passed both tests in both spins.

The [80-digit check](expanded/scattering/energy_witness.csv) finds a negative direction in the entrance submatrix alone. For a trial vector with unit free interior norm, the shifted form at 32 fm was −5.805 MeV for spin zero and −4.476 MeV for spin two. The derivative contributions caused by the projection were −11.139 and −8.950 MeV. The independent evaluation agreed with the two-word matrices to within $10^{-24}$ MeV. These are numerical defects in the projection. [Smoothing the cutoff](expanded/scattering/taper.csv) over 2 to 24 fm still left a negative direction in both spin sectors. No failed form was used to calculate a gain.

Even among accepted cases, small total changes can hide instability. From rank two to three at 32 fm, driven event counts changed by at most 0.287%, while the spin-zero gain changed by up to 9.51%. Moving the reference join from 32 to 33 fm changed total event counts by 0.094% or less. Moving it farther produced much larger changes.

## Precision and limits

- The [direct refactorizations](expanded/scattering/endpoints.csv) at 0 and 100 eV agree with the rank-two partial currents to within $2.3\times10^{-15}$ at three joins. Across the [accepted cases](expanded/scattering/diagnostics.csv), changing the response expansion from degree five to seven affected currents by at most $3.2\times10^{-10}$.
- [Propagation from 32 to 40 fm](expanded/scattering/relocation.csv) changed normalized currents by less than $3.7\times10^{-16}$. Moving farther in the [fixed free exterior](expanded/scattering/exterior.csv) preserved them to better than $10^{-50}$. Moving the inner join also changes which interactions the model retains.
- The [50-digit readout](expanded/precision_audit.csv) checked 180 direct drives and 90 thermal settings. The largest relative change in gross gain was $5.69\times10^{-14}$ or less. The reaction calculation uses mixed precision. It shares electronic inputs, trajectories, work and stored response coefficients with the standard calculation.
- The [separate fixed-work estimate](../../docs/window_bound.md) allows arbitrary unitary nuclear dynamics inside 50 fm with the same exterior and drives, at most one event per pair and 4.1 MeV per event. Its estimated ceiling on the finest grids is $7.87\times10^{-53}$. The exterior tail estimates have no certified error bounds. This remains a conditional check on this setup.

This calculation uses a calibrated nuclear interaction and finite breakup pseudostates. The exact scalar integrals cover selected uncontracted overlaps. A complete solution still needs a consistent treatment of derivatives, surface terms, angular and potential integrals across all rearranged partitions **before** eliminating the closed channels. The sampled gains give no evidence of break-even in these crystals. They cannot establish a material-independent bound.
