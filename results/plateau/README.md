# Individual D–D reaction rates in ten crystals

**No tested crystal recovered its drive energy.** The reference calculation returned 7.27 × 10⁻¹⁰¹ of the positive work for the best pulse. Even after selecting the best nuclear result and pulse on the finest available electronic mesh for each path, the largest gain was 7.29 × 10⁻¹⁰¹. Break-even requires a gain of 1.

The [new calculation](../../docs/plateau.md) expands the deuteron, open, closed and compact bases. It repeats the microscopic solve at five different matching radii. With the same electronic and vibrational inputs as before, all six partial rates in every crystal met the local 1% test. The largest adjacent change was **0.6187%**. There is measurable residual dependence.

## Energy balance by crystal

We choose a single pulse for each material using the 42 fm reference. The mean rate is the expected number of fusion events per pair divided by the pulse duration. It includes background reactions. The range reselects the best pulse under each of 23 nuclear solutions. These are sensitivity ranges, with no statistical confidence interpretation.

| Crystal | Mean rate per pair (s⁻¹) | Reference gain | Minimum best gain | Maximum best gain |
| --- | ---: | ---: | ---: | ---: |
| TiD₁.₅, adjacent vacancies | 5.61 × 10⁻⁹⁷ | 7.27 × 10⁻¹⁰¹ | 7.26 × 10⁻¹⁰¹ | 7.29 × 10⁻¹⁰¹ |
| PdD | 1.11 × 10⁻⁹⁸ | 6.59 × 10⁻¹⁰¹ | 6.58 × 10⁻¹⁰¹ | 6.61 × 10⁻¹⁰¹ |
| Tetragonal TiD₂ | 1.42 × 10⁻⁹⁷ | 1.64 × 10⁻¹⁰¹ | 1.64 × 10⁻¹⁰¹ | 1.64 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 6.83 × 10⁻⁹⁸ | 8.22 × 10⁻¹⁰² | 8.20 × 10⁻¹⁰² | 8.24 × 10⁻¹⁰² |
| ZrD₂ | 5.05 × 10⁻⁹⁸ | 5.98 × 10⁻¹⁰² | 5.97 × 10⁻¹⁰² | 5.99 × 10⁻¹⁰² |
| Cubic TiD₂ | 4.08 × 10⁻⁹⁸ | 4.83 × 10⁻¹⁰² | 4.82 × 10⁻¹⁰² | 4.84 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.57 × 10⁻⁹⁸ | 1.80 × 10⁻¹⁰² | 1.80 × 10⁻¹⁰² | 1.80 × 10⁻¹⁰² |
| PdD₀.₇₅ | 2.71 × 10⁻¹⁰⁰ | 1.07 × 10⁻¹⁰² | 1.07 × 10⁻¹⁰² | 1.08 × 10⁻¹⁰² |
| YD₂ | 5.19 × 10⁻¹⁰³ | 2.89 × 10⁻¹⁰⁶ | 2.89 × 10⁻¹⁰⁶ | 2.90 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 7.60 × 10⁻¹⁰³ | 9.79 × 10⁻¹⁰⁷ | 9.77 × 10⁻¹⁰⁷ | 9.81 × 10⁻¹⁰⁷ |

The leading case is TiD₁.₅ with adjacent vacancies, 2% expansion, sites 8–9 and in-phase pulses at 300 K. Over 406.113 fs the drive deposited 0.0115375 eV of positive work per pair. The expected 2.28 × 10⁻¹⁰⁹ events return 8.39 × 10⁻¹⁰³ eV in fusion products. Using the largest basis on this same pulse gives a rate of 5.625 × 10⁻⁹⁷ events per pair per second, an expected output of 8.407 × 10⁻¹⁰³ eV and a gain of 7.286 × 10⁻¹⁰¹. The maximum over the entire nuclear scan, 7.291 × 10⁻¹⁰¹, uses only nine deuteron lengths. This accounting credits all released energy and omits preparation and conversion losses.

**The electronic grid matters.** The [reference replay](expanded/summary.json) also includes coarse grids and alternative potentials. Among all 720 drives its highest gain was 3.75 × 10⁻⁸⁹ in PdD on mesh 2 with the join040 potential. For the direct potential at 2% expansion, sites 4–5 and 270° phase, changing PdD from mesh 2 to mesh 4 changes the pulse duration from 26.44 ps to 1.50 ps and the gain from 1.62 × 10⁻⁸⁹ to 5.72 × 10⁻¹⁰¹. The 40 checks with 64 vibrational levels gave at most 1.64 × 10⁻⁸⁹. Increasing the vibrational basis leaves the electronic mesh unchanged. These differences limit absolute rate predictions. No run approached break-even.

[Reference rates for each crystal](rates.csv) · [Six partial rates on the largest basis](largest_rates.csv) · [Gain ranges](gains.csv) · [All reference drives](expanded/driven.csv) · [Refinement runs](expanded/refinement.csv)

## Testing each channel

The comparison holds the pulse or equilibrium setting fixed. It covers 180 direct drives at 300 K and 90 unforced settings at 100 and 300 K. Across 23 nuclear solutions that gives 4,140 driven and 2,070 thermal results. Every point resolves both products in the spin-zero S wave and the two spin-two D waves. The chart takes the largest relative change for each channel over all settings and every neighboring step.

![Maximum adjacent changes in the six product rates across seven scans and four matching-radius steps](convergence.png)

The last-three-step test has a strict 1% threshold. The all-step check adds the 40 to 41 fm interval. The span measures maximum divided by minimum minus one at the **same setting** before taking the largest result. The table also compares with the old joint calculation at 33 fm. Its sign gives the direction of the revision. Several parameters changed together between studies.

| Channel | Largest step | Largest radius step | Span over 40–44 fm | Largest span within one scan | Span over all solutions | Change from 33 fm study |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ¹S₀, p + t | 0.2456% | 0.196% | 0.6768% | 0.6768% | 0.9974% | -2.694% |
| ¹S₀, n + ³He | 0.445% | 0.2337% | 0.7469% | 0.7669% | 1.125% | -3.791% |
| ¹D₂, p + t | 0.6187% | 0.01112% | 0.0399% | 0.784% | 0.8248% | -0.03832% |
| ¹D₂, n + ³He | 0.4485% | 0.007749% | 0.01192% | 0.5533% | 0.6566% | -0.09674% |
| ³D₂, p + t | 0.1274% | 0.01095% | 0.03628% | 0.324% | 0.3264% | +0.104% |
| ³D₂, n + ³He | 0.1583% | 0.01193% | 0.02132% | 0.3609% | 0.3629% | +0.1629% |

The total rate changed by at most 0.1823% on an adjacent step. The greatest partial-rate change when all five basis sizes increased together was 0.5864%. Even the largest full span within a single scan was below 1%. Comparing every solution with the largest simultaneous basis, the maximum absolute relative deviation was 0.7780%.

**One broader comparison exceeded 1%.** The spin-zero neutron rate spanned 1.125% across all solutions. The extreme values came from two different reductions of the reference, one with nine deuteron lengths and one with 96 compact functions per block. The same channel showed this effect in all ten crystals. The largest span occurred in the PdD₀.₇₅ thermal calculation. Retaining both extremes makes clear why the local tests cannot establish a global 1% error bound.

[Changes by crystal and channel](channels.csv) · [Every adjacent step](expanded/channel_steps.csv) · [Full spans within scans](expanded/channel_stability.csv) · [Driven counts and rates](expanded/channel_driven.csv) · [Thermal rates](expanded/thermal_variations.csv) · [Previous versus current](previous.csv)

## What changed the radius sensitivity

- The isolated deuteron's D component had a spurious sign change on the previous grid. Twelve lengths reproduce the signs of both components throughout 15–46 fm. The worst amplitude discrepancy on that fit interval is 5.12% or less. The [tail comparison](tails.csv) concerns the internal proton–neutron coordinate.
- In the [separated-wave test](expanded/scattering/radial.csv), the largest squared-amplitude error over 40–44 fm fell from 14.23% to 0.0301% or less. In the [small interacting calculation](pilot.csv) the neutron threshold spread over 36–44 fm fell from 4.87% to 0.468% with the new radial grid.
- With all microscopic terms recomputed, the largest span over 40–44 fm is 0.7469% at a common readout radius. Using [each microscopic boundary directly](native_channels.csv) gives 0.7264%. Moving to 40 fm changes the readout by at most 0.0205% in the [paired comparison](native_transport.csv). The [finite electronic potential](transport.csv) varies by at most 1.54 × 10⁻⁵ eV over this interval. The native comparison also includes differences between nuclear and crystal masses and charge coefficients.

The [nuclear manifest](expanded/scattering/convergence.csv) includes ranks, energy releases and threshold reaction factors. The [overlap and residual checks](expanded/scattering/diagnostics.csv) use the full selected basis after the radial coordinate change. The [independent 50-digit readout](expanded/precision_audit.csv) agrees with the reference partial rates to a worst relative difference of 1.20 × 10⁻¹³. This tests the readout with shared inputs. It does not validate the physical interaction or establish 50-digit accuracy of the integrals.

## How strongly does the energy result depend on nuclear convergence?

The [finite-time comparison](../../docs/window_bound.md) keeps the exterior dynamics, initial retained crystal states and positive-work budgets fixed. It permits arbitrary interior coupling confined inside 50 fm. Allowing 4.5 MeV per event covers all calculated releases. With the archived numerical tail estimates, the [conditional gain ceiling](ceilings.csv) is 8.64 × 10⁻⁵³ on the 156 preferred direct pulses and at most 1.55 × 10⁻⁴⁴ over all 760 windows. This comparison has no certified error bound on the crystal tails.

The calculation uses a fitted interaction, a finite set of partial waves and discrete states to approximate virtual breakup. Neither the convergence test nor the fixed-work comparison excludes other materials or other ways of preparing the entrance state. [Methods and reproduction commands](../../docs/plateau.md#reproduction)
