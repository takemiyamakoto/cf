# Can the nuclear reaction repay the drive?

The [subsequent tensor calculation](../tensor/README.md) adds the spin-quintet contribution to the singlet results described here.

**No tested crystal reached break-even.** We replaced the fitted contact rate with a four-nucleon scattering calculation for the spin-singlet reaction. We also used a separate published calculation to check the scale of the total rate, including a major transition that our nuclear interaction cannot describe.

The largest modeled fusion energy divided by positive drive work was **7.26 × 10⁻¹⁰²** for the calculated singlet contribution on the preferred electronic grids. The published tensor-inclusive benchmark gave **1.25 × 10⁻¹⁰⁰** at the same settings. A value of 1 would repay the drive. Both estimates assume perfect delivery of drive energy, full use of all primary fusion energy and no other costs.

![Calculated singlet gain, tensor-inclusive benchmark and conditional surface bound by crystal](gains.png)

## What the two estimates measure

**New microscopic calculation.** We solved the four-nucleon problem with a [finite-cutoff low-energy nuclear interaction](../../docs/four_body.md) constrained by nucleon scattering and nuclear binding data. We calculated deuteron, triton and helium-3 internal states, antisymmetrized the four particles and coupled the incoming D–D wave to proton plus triton and neutron plus helium-3 exit waves. We solved for the outgoing flux at each local crystal energy. There is no fitted D–D reaction rate or fusion cross section in this calculation.

**Scope of that calculation.** The central interaction describes the $0^+$ singlet contribution. It omits the important tensor-driven $2^+$ transition from a spin-quintet S wave to outgoing D waves, discussed by [Arai et al., Fig. 4](https://doi.org/10.1088/1742-6596/436/1/012024). The singlet column assumes independent unpolarized spins on two sites. It is a partial contribution. It cannot establish the full fusion rate.

**Published comparison.** We took both unpolarized threshold predictions from [Viviani et al.](https://inspirehep.net/files/fc3a3fe08ab5d1beaa365ec51e2c7565#page=3), who calculated scattering with chiral two- and three-nucleon forces. For this comparison only, we converted those predictions to the [earlier local rate convention](../../docs/chiral.md). This retains a contact approximation and provides an independent estimate of scale. The chiral prediction includes the singlet, so the two columns must never be added. It lowers the earlier gross gain by about 7.45% at fixed settings.

## How the crystals compare

The [direct potential](../inner/README.md) uses each crystal's calculated short-distance electronic response through 0.20 Å. We first select the finest available outer electronic grid per strain and bond, independently of gain. We then select each crystal's highest driven singlet gain. All ten maxima were at +2% linear strain, the edge of the search. The table shows the same settings for both reaction calculations. See [leaders.csv](leaders.csv) for pulse phases, bond indices, yields and work.

| Crystal | Singlet contribution to gain | Tensor-inclusive comparison |
| --- | ---: | ---: |
| TiD₁.₅ with adjacent vacancies | 7.26 × 10⁻¹⁰² | 1.25 × 10⁻¹⁰⁰ |
| PdD | 6.58 × 10⁻¹⁰² | 1.13 × 10⁻¹⁰⁰ |
| Tetragonal TiD₂ | 1.64 × 10⁻¹⁰² | 2.81 × 10⁻¹⁰¹ |
| TiD₁.₅, order 2 | 8.20 × 10⁻¹⁰³ | 1.41 × 10⁻¹⁰¹ |
| ZrD₂ | 5.96 × 10⁻¹⁰³ | 1.03 × 10⁻¹⁰¹ |
| Cubic TiD₂ | 4.82 × 10⁻¹⁰³ | 8.29 × 10⁻¹⁰² |
| TiD₁.₅, order 3 | 1.80 × 10⁻¹⁰³ | 3.09 × 10⁻¹⁰² |
| PdD₀.₇₅ | 1.07 × 10⁻¹⁰³ | 1.84 × 10⁻¹⁰² |
| YD₂ | 2.89 × 10⁻¹⁰⁷ | 4.96 × 10⁻¹⁰⁶ |
| ZrD₁.₅ | 9.77 × 10⁻¹⁰⁸ | 1.68 × 10⁻¹⁰⁶ |

### Energy accounting for the leading pair

The adjacent-vacancy TiD₁.₅ cell, sites 8 and 9, gave the largest direct gain on the preferred grids with the second pulse at 0°. Over 406 fs at 300 K the calculation gives the following per-pair quantities.

| Quantity | Result |
| --- | ---: |
| Positive work delivered to the pair | 0.01154 eV |
| Expected singlet reactions without driving | 1.37 × 10⁻¹¹² |
| Expected proton plus triton outcomes with driving | 1.29 × 10⁻¹¹⁰ |
| Expected neutron plus helium-3 outcomes with driving | 9.83 × 10⁻¹¹¹ |
| Total expected singlet reactions with driving | 2.28 × 10⁻¹¹⁰ |
| Expected energy released | 8.37 × 10⁻¹⁰⁴ eV |
| Gain from reactions above the undriven count | 7.21 × 10⁻¹⁰² |

Driving raised the predicted count about 166-fold. The initially tiny probability of approaching nuclear distances still limits the outcome. The nuclear Hamiltonian gives 3.994 MeV per proton-channel event and 3.258 MeV per neutron-channel event. The expected energy is the sum of each count times its release. Giving the entire pair a spin-singlet state instead would multiply the predicted singlet count by nine if the exterior state were unchanged.

## Could a different choice change the conclusion?

The rerun spans [720 driven cases](driven.csv), [360 thermal cases](thermal.csv) and [40 higher-resolution repeats](refinement.csv). The driven set includes 180 direct cases, 360 alternative electronic joins or interpolations and 180 quadratic controls. We solved the new nuclear calculation for every potential, including the controls. Each of 45 combined paths and four potential choices has 40 vibrational levels. Their [7,200 local matching energies](levels.csv) span 36.13–46.94 eV. Those energies set the conditions for matching to the nuclear calculation. They do not describe a beam of energetic ions.

| Selection | Largest singlet gain | Largest chiral comparison |
| --- | ---: | ---: |
| 156 direct cases on preferred grids | 7.26 × 10⁻¹⁰² | 1.25 × 10⁻¹⁰⁰ |
| 180 direct cases including coarser palladium grids | 1.62 × 10⁻⁹⁰ | 2.78 × 10⁻⁸⁹ |
| All 720 cases including changes to the potential | 3.74 × 10⁻⁹⁰ | 6.43 × 10⁻⁸⁹ |

The coarser outer grid for expanded PdD gives a much larger gain and the pulses add only about 0.002% to the undriven count in the most favorable case. The material ranking remains sensitive to electronic sampling. Even simultaneously raising both published chiral threshold factors by the quoted cutoff spreads gives a maximum of 6.64 × 10⁻⁸⁹.

### Checks that do not use a fitted nuclear rate

1. **Vary the nuclear boundary.** We allow every vibrational level its most favorable passive boundary with nonnegative real logarithmic derivative and allow any normalized state in the 40-level basis. We credit 4.1 MeV per event and use the same positive work and duration. The largest [conditional ceiling](../../docs/exterior.md) over all 720 cases was 1.73 × 10⁻⁶⁴. The figure above shows this ceiling for each leading case. Some resonant boundary conditions lie outside this class.
2. **Vary the interior Hamiltonian over a finite time.** A [separate calculation](../../docs/window_bound.md) allows arbitrary self-adjoint interior dynamics confined below 50 fm, including resonances. It holds the prepared exterior subspace, drive and bath operations, observation schedule and reference work fixed, and credits at most one recorded reaction per pair. The largest [estimated ceiling](window_bound.csv) was 6.27 × 10⁻⁵¹ in the 720 standard windows and 1.41 × 10⁻⁴⁴ in the 40 refined windows. The latter permits arbitrary occupation of more excited states. The continuum inequality uses numerical wavefunction tails, so these values are conditional numerical estimates.

Neither argument bounds all crystal structures, longer preparation histories, collective modes, different energy budgets or other mechanisms acting outside nuclear distances.

## Numerical verification

- The [nuclear table](scattering/convergence.csv) gives binding energies of 2.214, 8.422, 7.686 and 28.426 MeV for the deuteron, triton, helion and alpha particle. They agree with the same interaction's [published calculation, Table II](https://arxiv.org/pdf/2509.11180#page=3) within 0.003 MeV. An independent Coulomb calculation checks scattering unitarity, reciprocity and flux conservation.
- The singlet contribution to the unpolarized free-beam S factor at threshold is 6.70 keV b for the proton branch and 5.09 keV b for the neutron branch. These diagnostics come from the scattering matrix. The calculation of crystal gain never uses them as inputs.
- [Twelve nuclear settings](variations.csv) including the primary one were evaluated on all 180 direct trajectories. Moving the matching surface from 40 to 48 fm changed the gain by less than 0.04%. Reducing it to 32 fm changed the gain by up to a factor of 1.03. The deliberately short Gaussian basis changed it by a factor as large as 1.62. The largest singlet gain across these 2,160 evaluations was 2.61 × 10⁻⁹⁰.
- Increasing the crystal basis to 64 vibrational states, halving the spatial step and refining the time resolution changed the directly simulated singlet gains by less than 1% in the 40 checks. These comparisons assess numerical resolution within the chosen model. They do not constrain the missing tensor transition, electronic functional error or the assumptions about fixing the surrounding lattice.
- [Tests](../../tests/test_nuclear.py) reconstruct fluxes for all levels, reproduce thermal rates and verify energy accounting for every driven case. Changing the old contact coefficient by 20 orders of magnitude leaves both new branch counts unchanged.

[Reproduce the crystal rerun](../../docs/nuclear.md#archive-and-reproduction) · [Rebuild the nuclear calculation](../../docs/four_body.md#reproduction) · [Scattering data](scattering) · [Summary](summary.json)
