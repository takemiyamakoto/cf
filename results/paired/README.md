# D–D fusion with larger internal cluster bases

**None of the ten crystal structures reached break-even.** For the primary nuclear solution and the finest available electronic grid on each path, the largest gross energy ratio was $Q=7.94\times10^{-101}$. The largest value in any standard setting, including coarser electronic grids and alternative potentials, was $4.09\times10^{-89}$. Break-even requires $Q=1$.

**The absolute rates remain unconverged for all ten structures.** The expanded triton and helium-3 bases passed the 1% test at both reference joins. The combined deuteron and three-body basis, the closed-channel widths and the inner matching radii failed it. The exterior Coulomb propagation was stable. All gains below are conditional simulation results.

[Methods and reproduction](../../docs/paired.md) · [Nuclear solutions](expanded/scattering/convergence.csv) · [By crystal](crystals.csv) · [Each drive](expanded/driven.csv) · [Thermal rates](expanded/thermal.csv)

## What the best drive returns

The highest gain on the finest direct grids was in TiD₁.₅ with adjacent vacancies, 2% expansion, sites 8 and 9 driven in phase at 300 K. The pulse took 406.1 fs and supplied 0.01154 eV per pair. The calculated mean event counts per pair were $1.174\times10^{-109}$ in the proton–triton branch and $1.314\times10^{-109}$ in the neutron–helium-3 branch. Crediting the full releases of 4.0663 and 3.3380 MeV gives an expected **9.16 × 10⁻¹⁰³ eV** of fusion energy per pair. Subtracting the undriven background gives $Q=7.89\times10^{-101}$. Preparation, cooling and conversion losses would lower the gross return.

Each row uses the [best direct drive](expanded/leaders.csv) for that crystal after selecting the finest available electronic grid per path. Rates are driven events, including background, divided by pulse duration. The rate and gain have different denominators, so their rankings can differ.

| Crystal | Mean rate per pair, s⁻¹ | Gross gain |
| --- | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 6.13 × 10⁻⁹⁷ | 7.94 × 10⁻¹⁰¹ |
| PdD | 1.21 × 10⁻⁹⁸ | 7.20 × 10⁻¹⁰¹ |
| Tetragonal TiD₂ | 1.55 × 10⁻⁹⁷ | 1.79 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 7.45 × 10⁻⁹⁸ | 8.97 × 10⁻¹⁰² |
| ZrD₂ | 5.51 × 10⁻⁹⁸ | 6.53 × 10⁻¹⁰² |
| Cubic TiD₂ | 4.45 × 10⁻⁹⁸ | 5.28 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.71 × 10⁻⁹⁸ | 1.97 × 10⁻¹⁰² |
| PdD₀.₇₅ | 2.96 × 10⁻¹⁰⁰ | 1.17 × 10⁻¹⁰² |
| YD₂ | 5.67 × 10⁻¹⁰³ | 3.16 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 8.29 × 10⁻¹⁰³ | 1.07 × 10⁻¹⁰⁶ |

The [summary](expanded/summary.json) includes 720 standard settings, of which 180 use the direct potentials and 156 also use the finest available grid. The maximum across the 180 was $1.77\times10^{-89}$ for expanded PdD. The [40 refined vibrational calculations](expanded/refinement.csv) reached $1.79\times10^{-89}$. Across [65 nuclear solutions on all 180 direct drives](expanded/variations.csv), the maximum was $1.77\times10^{-89}$. The much larger gains on coarse electronic grids show how sensitive these tiny wavefunction tails are to the crystal calculation.

## What converged

The [primary calculation](expanded/scattering/primary.npz) uses 26 internal deuteron states, 136 states of each trimer, all excited products at nine closed relative widths and 448 compact functions per angular block. It keeps 15 open widths per channel and the previous 26 fm inner join for comparison. The spin-zero and spin-two systems have 6,521 and 9,877 microscopic coordinates. A second calculation uses 16 open widths and a 32 fm join. The previous [compact-basis test](../integrals/README.md) used a smaller intrinsic space. Its convergence does not automatically carry over.

Each of the last three steps must change every monitored quantity by less than 1%. The driven test covers event count, gross gain and the gain from each spin. The thermal test covers the total, both branches and all six partial rates at 100 and 300 K. The table gives the **largest absolute percentage change** on any of those steps. The rate column uses event count at fixed duration. Driven and thermal columns include all their respective observables.

| Quantity varied | Largest driven rate change | Largest driven change | Largest thermal change | Drives passing | Crystals passing thermal test |
| --- | ---: | ---: | ---: | ---: | ---: |
| Both cluster bases, 26 fm | 1.9755% | 1.978% | 2.907% | 0/180 | 0/10 |
| Trimers only, 26 fm | 0.0032% | 0.020% | 0.039% | 180/180 | 10/10 |
| Both cluster bases, 32 fm | 3.0721% | 3.915% | 8.977% | 0/180 | 0/10 |
| Trimers only, 32 fm | 0.0388% | 0.104% | 0.118% | 180/180 | 10/10 |
| Closed widths, 6 through 9 | 2.7644% | 3.927% | 4.708% | 0/180 | 0/10 |
| Common join, 15 / 15 widths | 12.0269% | 16.824% | 20.290% | 0/180 | 0/10 |
| Common join, 16 / 16 widths | 6.9166% | 9.710% | 11.695% | 0/180 | 0/10 |
| Common join, 16 / 17 widths | 2.5793% | 3.802% | 4.704% | 0/180 | 0/10 |
| Common join, 16 / 18 widths | 3.1429% | 20.331% | 1,511% | 0/180 | 0/10 |

The first three increases enlarge the deuteron basis from 20 to 26 and each trimer from 112 to 124. The last increase in that sequence changed driven rates by at most 0.096% at 26 fm, but the first increase exceeded 1%. The next three increases hold the deuteron fixed and take the trimers to 136. They establish stability with respect to those particular three-body additions alone.

[All 16 scans](stability.csv) · [Individual steps](steps.csv) · [Drive comparisons](comparison.csv) · [5,850 thermal calculations](expanded/thermal_variations.csv) · [Thermal changes by crystal](expanded/thermal_steps.csv) · [Basis manifest](expanded/scattering/sequence.csv)

## Which radius matters?

![Common join sensitivity and acceptance of radial bases by radius](matching.png)

Moving both inner joins from 26 to 27 fm lowered the primary driven rates by about **3.33%** in every crystal. Holding the product join fixed and moving the entrance alone lowered them by 0.96%. Moving the products alone lowered them by 2.39%. The changes need not add linearly.

The apparently flat total in some tests hides compensating errors. At 16 entrance widths and 17 product widths with the entrance fixed at 32 fm, moving the product join from 30 to 31 fm changed the event count by just 0.22%. The gains from spin zero and spin two changed by 4.15% and 1.42% respectively. This fails the same test applied to the other sequences.

The [free-channel check](expanded/scattering/free_join.csv) at 26 fm improved from 6.87% maximum relative Green-function error with 15 widths to 0.000340% with 18. In the interacting calculation the longer lengths made positivity harder to maintain. Of 304 common-radius choices on the largest grid, 101 passed the overlap and shifted-energy tests in both spins. None with 18 widths in both entrance and products passed through 40 fm. The [screen](expanded/scattering/screen.csv) includes all 608 spin-specific attempts.

## Precision and remaining uncertainty

- The [ten-width overlap witness](expanded/scattering/witness.csv) has a Rayleigh quotient of $-9.59\times10^{-17}$ in the assembled spin-two interior, evaluated using both words of each matrix element. This failure precedes radial matching. Nine widths passed in both sectors. The cause of the small negative direction in the input matrix is unresolved.
- [Direct solutions at 0 and 100 eV](expanded/scattering/endpoints.csv) agree with the refined energy series to within $1.7\times10^{-15}$ in partial currents at the three checked joins. The largest [degree-five to degree-seven change](expanded/scattering/diagnostics.csv) in any accepted solution was $3.2\times10^{-10}$.
- [Propagating from 26 to 40 fm](expanded/scattering/relocation.csv) changed normalized currents by at most $3.3\times10^{-16}$ at the reference energies. Moving farther through the [fixed exterior](expanded/scattering/exterior.csv) preserved them to better than $10^{-50}$ at 50-digit working precision with guard digits.
- The [50-digit crystal readout](expanded/precision_audit.csv) rechecks all 180 direct drives and 90 thermal settings. The largest relative change in gross gain was $5.93\times10^{-14}$. It shares the existing electronic potentials, vibrational motion, density matrices, work and rounded nuclear responses with the standard run. See [what used higher precision](../../docs/paired.md#crystal-inputs-and-limits).

A [separate finite-time estimate](../../docs/window_bound.md) allows arbitrary unitary nuclear dynamics confined inside 50 fm while keeping the same crystal exterior, initial subspace, bath, pulses and positive work budget. With at most one event per pair and 4.1 MeV per event, its estimated ceiling on $Q$ is $7.87\times10^{-53}$ on the finest direct grids, $6.27\times10^{-51}$ across standard settings and $1.41\times10^{-44}$ across refined settings. The [archive tests](../../tests/test_paired_archive.py) compare all 760 work budgets with the [reference calculation](../coupled/window_bound.csv). The exterior tail estimates lack certified error bars. These comparisons apply to the stated model and drives.

The limiting calculation is the coupling of microscopic channels to the exterior. A further test needs matrix elements restricted consistently to the interior, including exchange and rearrangement, or an independently validated scattering formulation. The present calculation subtracts analytic free tails while retaining uncut microscopic corrections. Moving the join tests that approximation and the finite radial basis together.
