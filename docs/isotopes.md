# Proton–deuteron pairs in the same crystals

Would a lighter pair bring these crystals closer to break-even? Swapping one deuteron for a proton raises the energy gain by **13 to 15 powers of ten** on every path. The best gain becomes **1.8 × 10⁻⁸⁶**, still 86 powers of ten short of the 1 needed. The [results](../results/isotopes/README.md) list every crystal.

The [replay](../src/cf/energy/isotopes.py) covers all 39 bond and strain paths of the [refined study](refined.md), on the 6³ electronic mesh and the finest inner grid. Each path uses the same four pulse phases, 300 K drive bath and 100 K and 300 K thermal rates. D–D is the control and D–T is a contrast.

## Reaction and contact rate

The reaction is p + d → ³He + γ. The rest masses give Q = 5.493 MeV, nearly all of it in the photon. We credit the whole amount, as the D–D study credits neutrons. Capturing a 5.5 MeV photon would need thick shielding around the crystal.

The electronic energy curve depends on the nuclear charges, not the masses, so each archived curve is reused. Three things change.

- **Reduced mass.** It falls from 1.007 u for D–D to 0.671 u for p–D. This sets the vibrations and the tunneling.
- **Contact coefficient.** We use A = S(0)/(παμc) as in the [pair model](pair.md), with the p–D values of S(0) and μ.
- **Energy release.** The drive code credits 3.65 MeV per D–D event. We rescale each gain to the pair's own Q.

| Pair | S(0) | A (cm³/s) | Q (MeV) |
|---|---:|---:|---:|
| D–D | 0.11 MeV b | 1.53 × 10⁻¹⁶ | 3.65 |
| p–D | 0.203 eV b | 4.24 × 10⁻²² | 5.493 |
| D–T | 11.7 MeV b | 1.36 × 10⁻¹⁴ | 17.589 |

The p–D value is the [Solar Fusion III recommendation](https://arxiv.org/html/2405.06470v3), 0.2028 ± 0.0051 eV b. The [2002 LUNA measurement](https://archive.int.washington.edu/PROGRAMS/solar_papers/p+7Be/Luna_s12_02.pdf) extrapolated to 0.216 ± 0.010 eV b. A [fit that includes LUNA's 2020 data](https://arxiv.org/pdf/2011.11537v1#page=21) gives 0.2121 eV b. The choice moves the rate by about 6%. The D–D value is the one already in the pair model. The D–T value comes from the Bosch–Hale fit in [`cf.energy.fuels`](../src/cf/energy/fuels.py), evaluated between 0.5 and 1 keV.

**This S(0) is generous.** The pair model holds one s-wave state. About half of S(0) comes from incoming p waves. A [recent calculation](https://arxiv.org/html/2405.03210v1) gives 0.113 eV b from s waves out of 0.211 eV b. Using only that part would lower every p–D rate by a factor of 1.8.

**No exchange factor applies.** A proton and a deuteron are distinguishable, so the unpolarized beam S(0) applies to a pair on two sites without correction. That is not true for D–D, as the [six-channel comparison](#checks) shows.

## Unequal masses

The [electronic paths](nonlinear.md#coordinates-and-electronic-calculation) move the two nuclei symmetrically about their midpoint. Equal masses can follow that motion with their center of mass at rest. A proton and a deuteron cannot. If their center of mass stays put, the midpoint slides by one sixth of the change in separation. That is 0.38 Å over the full 2.26 Å approach on the best path. No electronic calculation covers those positions.

We bracket the effect with three versions of the motion. Let m₁ and m₂ be the masses, M their sum, r the separation and d its starting value.

| Version | Inertia | Potential | Meaning |
|---|---|---|---|
| `free` | m₁m₂/M | archived curve | Sliding costs nothing. This is the headline result. |
| `harmonic` | m₁m₂/M | adds ½V″(d)[(m₂−m₁)/M]²(r−d)² | Sliding stretches equal springs at the two sites. |
| `midpoint` | M/4 | archived curve | The midpoint cannot slide. |

The kinetic energy is never less than ½μṙ². So if the midpoint is the cheapest place for the pair at each separation, the `free` version has the smallest possible tunneling exponent and its rate is an upper estimate. The `midpoint` version is one motion that the pair could follow, so it gives a lower estimate. Both statements concern the leading exponent. They omit sideways zero-point motion. If a closing pair prefers to leave the midpoint, neither holds, and the D–D paths share that problem.

Across the 39 paths the harmonic version lowers the gain by 0.05 to 2.4 powers of ten. The midpoint version lowers it by 5.1 to 5.6. Both leave p–D ahead of D–D. D–T uses only the `free` version.

## How the drive couples

The [drive](dynamics.md) is a force on the separation, scaled so that its first transition has a coupling of 4% of the gap. Each isotope pair has its own gap, so the carrier frequency, pulse length and work change with it. The relaxation times stay at 1 ps and 0.5 ps.

For D–D the model names no source for that force, because a uniform electric field pushes both nuclei equally. For p–D it can stretch the pair. The light nucleus accelerates more, and the effective charge on the separation is (m₂−m₁)/M = 0.333 e if each nucleus carries one unscreened charge. The strongest pulse on the best path would then need 9.3 × 10⁸ V/m inside the metal. We do not model how such a field could get there.

## Checks

**Free molecules.** The HD rate matches the published one. [Koonin and Nauenberg](https://www.newenergytimes.com/v2/library/1989/1989KooninNauenberg.shtml) tabulate log₁₀ rates of −55.0 for p + d, −63.5 for d + d and −68.9 for d + t. We use the [same analytic potential](molecule.md) for all three. With their coefficient and their 10.6 fm sampling radius we get −54.97, −63.40 and −68.68. With point contact and the coefficients above, the rates are −55.27, −63.69 and −69.01. Their text says that p + d is 7.5 powers of ten faster than d + d. Their table gives 8.5, and so do we.

**Six reaction channels.** On every path the contact D–D gain is **1.850 times** the project's full six-channel gain, and the rate ratio is 1.865. An exchange factor explains it. A beam of identical deuterons reacts twice as often as the same distinguishable particles would, and the measured S(0) includes that factor. The six-channel calculation puts independent spins on two separate sites and [leaves the factor out](four_body.md). Its S factors sum to 118.3 keV b, so the expected ratio is 2 × 110/118.3 = 1.860. The p–D rates need no such correction. Against the six-channel D–D gains the p–D improvement is therefore larger, at 13.5 to 15.6 powers of ten.

**Barrier integral.** A separate [WKB quadrature](../src/cf/barrier.py) gives the change in the ground-state tunneling exponent from D–D to p–D. It agrees with the change in contact density from the wavefunctions within half a power of ten on the best path.

**Convergence.** We repeated the best p–D path in each crystal with 64 levels instead of 40, half the radial step, a quarter of the time step, and all three together. The largest change in log₁₀ gain was 0.0003, from the time step. The highest retained levels supply less than 10⁻²¹ of the contact.

## Power and thermal events

Gross gain credits every event in the window, including those that would have happened without the drive. A weak drive exploits this. In PdD, cutting the coupling from 0.04 to 0.001 raises the gross p–D gain from 1.0 × 10⁻⁸⁶ to 1.6 × 10⁻⁸³ while the rate falls slightly. The gain above thermal stays at 6 × 10⁻⁸⁸.

We therefore report events above thermal beside each gross gain. In the hydrides of Ti, Zr and Y at the standard drive, more than 99% of the best path's events are above thermal. In PdD only 6% are.

Power densities assume that every hydrogen nucleus belongs to exactly one p–D pair and that all pairs are driven at once. On the best path that is 3.2 × 10²² pairs/cm³. The fusion power during the pulses is 4.0 × 10⁻⁷² W/cm³, against 2.3 × 10¹⁴ W/cm³ of drive power. A random half-and-half mix of protons and deuterons would have about half as many p–D pairs.

## Harder drives

We raised the coupling to its limit of 0.25 and the pulse length to 20 cycles on the three best p–D paths, with 40 and 64 levels. A gain is accepted only if the two bases agree within 0.05 in log₁₀ and the highest levels supply less than 1% of the contact in both.

A converged number can still describe a crystal that would not survive. Hydrogen leaves its site in palladium with an [activation energy of 0.23 eV](https://www.nist.gov/node/566041). In yttrium dihydride the calculated barrier is [0.87 eV](https://www.osti.gov/pages/biblio/2479044-effect-impurities-hydrogen-defect-stability-migration-barrier-yttrium-dihydride-crystal), which we also use for the hydrides of Ti and Zr. We mark a drive as beyond the lattice when the states that supply the contact hold more than twice this energy, enough for both nuclei to leave. The model keeps them in place only because its outer wall is an [extrapolated quadratic](nonlinear.md#from-fixed-nuclei-energies-to-contact).

| Best p–D gain in TiD₁.₅ order 1, +2% | Gain | Mean energy of contributing states |
|---|---:|---:|
| Standard drive, coupling 0.04, 3 cycles | 1.8 × 10⁻⁸⁶ | 0.57 eV |
| Converged and within the lattice limit, 0.16, 3 cycles | 2.9 × 10⁻⁷⁹ | 1.69 eV |
| Converged but beyond the limit, 0.08, 20 cycles | 2.0 × 10⁻⁷⁰ | 3.12 eV |
| Rejected, 0.25, 20 cycles | not reported | 7.8 eV |

ZrD₂ behaves the same way. PdD responds much less, and its best drive above thermal is 8.0 × 10⁻⁸⁷ within the limit. The accepted gain of 2.9 × 10⁻⁷⁹ needs 3.5 × 10¹⁵ W/cm³ and puts 0.23 eV of work into each pair every 0.33 ps. It is still 79 powers of ten short.

D–D under the same drives stays 12 to 14 powers of ten behind wherever both are accepted. At coupling 0.25 and 20 cycles the D–D gain appears to reach 10⁻⁷⁰. That value fails the test, because it rises by 3.9 powers of ten when the basis grows from 40 to 64 levels.

## Limits

| Assumption | Effect on the best p–D gain |
|---|---|
| Midpoint free to slide | Lowers it by up to 5.6 powers of ten if wrong |
| Full S(0) in an s-wave model | Lowers it by a factor of 1.8 if only s waves count |
| [Hydrogen pseudopotential](hydrogen_check.md) | A trial shift raised it by a factor of 1.8 on three paths |
| 6³ electronic mesh | The last step changed the D–D rate by up to 6.2 times in PdD |
| Rigid lattice, one moving coordinate | Not estimated |
| 1 ps and 0.5 ps relaxation times | Assumed, not varied here |

The best path sits at +2% strain, the edge of the tested range. Every order of the crystals is provisional for the [reasons given for D–D](refined.md#errors-that-finer-grids-cannot-remove). None of the effects that we could estimate is close to 86 powers of ten. The result covers these ten crystals and this drive model. It is not a bound on other materials.

Work here means positive work on the pair alone. Lasers, cooling, isotope loading and heat conversion would all add to the input.

## Reproduction

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.energy.isotopes --out results/isotopes --jobs 2
python -m pytest tests/test_energy_isotopes.py
```

Add `--stages check` or `--stages drives` to repeat one part from an existing `paths.csv`. The full run takes about five minutes of processor time. The pseudopotential trial used [the published shift](../examples/pseudopotential_sensitivity.py) and is not archived.

The isotope swap changes constants inside `cf.pair` through a context manager that restores them on exit, even after an error. It is safe across processes but not across threads.
