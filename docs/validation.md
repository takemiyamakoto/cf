# Reproducing and interpreting the search

## Reference experiment

The [reference plan](../results/reference/summary.json) records the scenario grid, package versions and SHA-256 digest of the material data. The default run evaluates 7 input cells and 3 symmetry-inequivalent vacancy arrangements on the cubic TiD₂ sublattice. These are 10 ideal models, several of which share a distance and mode energy. At each of 3 isotropic linear strains and 3 screening lengths the code solves a separate quantum problem for each D–D distance shell up to 4.2 Å.

* **Thermal**. For 100 K and 300 K the code sums per-shell hazards multiplied by the number of undirected pairs per cm³. The primary power density uses 3.65 MeV per event. This credits all energy carried by reaction products. No power needed to maintain the assumed structure or temperature is included. There is no thermal gain ratio.
* **Driven**. Only the nearest shell enters the two-pulse calculation at 300 K. There are 4 relative phases. The drive has coupling 0.04, three cycles per pulse, one cycle of separation, three cycles of ringdown, a 1 ps relaxation scale and a 0.5 ps pure dephasing scale. The energy budget is per active pair. The time window depends on the calculated level spacing. The input proxies are positive work and an optional overhead. Coupling efficiency is one and overhead is zero in the reference.
* **Geometry**. The separate displacement calculation samples a 6 × 6 × 6 grid in each cell. It tests which patterns can move shared nuclei consistently. No geometric amplification factor is applied to fusion rates.

A short run uses `cf scan --quick --out run/small --plot`. For a custom scan, start with the `plan` object in the reference summary or set just the keys to change. Pass the resulting object to `cf scan --plan myplan.json --out run/custom`. Material names follow `cf catalog`. An empty material list includes all cells. Setting `vacancies` to false omits the three extra orderings.

## Numerical convergence

The reference uses 40 vibrational states, 0.003 Å radial steps and 40 steps per cycle. The [audit](../results/reference/audit.csv) repeats the leading case as follows.

| Change | log₁₀ gross gain |
| --- | ---: |
| Reference | −78.956696 |
| 0.0015 Å mesh | −78.956694 |
| 64 levels | −78.956696 |
| 80 steps per cycle | −78.956755 |
| 0.0015 Å, 64 levels and 160 steps per cycle | −78.956753 |

The last two differ slightly because summing only positive work resolves the times at which energy flow reverses. Combined refinement moves the estimate by about 0.013%. The finite-basis *bound* changes by nearly four decades as more excited levels become available. Only the actual trajectory appears converged here. No physical bound on an infinite-dimensional system follows.

Across the main grid the largest discrepancy between net work and heat plus stored energy is below 2 × 10⁻¹⁷ eV. The highest retained levels contribute less than 3 × 10⁻⁸ of the diagonal contact in these runs. These are diagnostics for retained states, with no guarantee about states outside the basis. Repeat the convergence checks for new parameters.

## Distinguishing interference from excitation

The 16 equally spaced second-pulse phases in the audit use identical coupling and pulse envelopes. At the leading material, strain and screening length, the largest expected count is about 0.28% above the mean count over these phases. The phase with the lowest energy cost can differ from the phase with the largest count. This test differs from the diagonal readout, which suppresses interference terms at fixed populations at each time. The [dynamics notes](dynamics.md) derive both readouts and explain the thermal comparison.

## Model uncertainty

Changing the screening length between 0.2, 0.4 and 0.6 Å moves the best log₁₀ gain across the grid from −78.96 to −104.75 to −118.64. The geometric ranking depends on the adopted vibrational inputs. A shorter nearest bond can be outweighed by a stiffer confining potential. Thus the ordering of the first two models, separated by just 0.31 decades, is especially tenuous.

The [sensitivity experiment](../results/reference/audit.json) uses a scrambled Sobol sequence of 32 points per host, sharing all nine normalized inputs between the highest-scoring host and cubic TiD₂. The sampled factors are the nominal optical quantum, screening length, strain, temperature, population relaxation, pure dephasing, detuning, drive coupling and phase. The JSON records the ranges and seed. No case reached parity. The points are a way to cover parameter space. They give no probability for a material to work. They do not explore different electronic potentials, spin-dependent channels, non-Markovian dynamics or other reaction mechanisms.

## Files and units

| File | Contents |
| --- | --- |
| [thermal.csv](../results/reference/thermal.csv) | Rates in s⁻¹ cm⁻³, power in W cm⁻³, first-shell share and edge diagnostics |
| [driven.csv](../results/reference/driven.csv) | Per-pair yields, controls, work, heat, trace error and gains |
| [audit.csv](../results/reference/audit.csv) | Mesh refinements, phase comparisons and sensitivity inputs with outputs |
| [trace/levels.csv](../results/reference/trace/levels.csv) | Level energies, log contact density, hazards and final occupations |
| [trace/history.csv](../results/reference/trace/history.csv) | Recorded endpoint observables, cumulative work and heat, plus the preceding interval's midpoint force |
| [trace/trace.json](../results/reference/trace/trace.json) | Cell, run settings and integrated results |
| [waves.json](../results/reference/waves.json) | Compatible periodic motions and analytic geometric bounds |
| [beam.json](../results/reference/beam.json) and [molecule.json](../results/reference/molecule.json) | Independent checks on measurement arithmetic and molecular contact |

All `log10_` fields use base 10. Energies with suffix `_ev` are eV, `_mev` denotes millielectronvolts, lengths `_a` are Å and times `_fs` are femtoseconds. `log10_events` is a log expected count **per pair in one window**. A small noninteger value describes a rare event. `log10_gain` uses total expected fusion output over the window. Values below zero mean the attributed cost exceeds the output. See [the budget](dynamics.md) for the signed, background-subtracted quantity.

Use a new output directory for each run. `cf trace --arrays` also saves a compressed NumPy archive with grid `x_a`, potential `potential_ev`, reduced wavefunctions `u[level,grid]`, energies `energies_ev` and final density matrix `final_rho`. A file can be opened with `numpy.load(path, allow_pickle=False)`. The contact comes from an inner solution matched in logarithmic coordinates, so the first sampled value of a wavefunction is unsuitable for reconstructing the rate.
