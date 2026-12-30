# What distance and screening would break-even need?

**A deuteron pair would have to sit about 0.07 to 0.08 Å apart to give 1 W/cm³ with no drive.** The closest pair we found in a metal hydride at normal pressure is 1.56 Å apart, about 20 times farther. At 100 GPa the closest is 1.11 Å, still 14 times too far. For a drive to repay its own work, the pair would have to be closer still, about 0.005 to 0.011 Å.

These distances come from the [pair model](pair.md) in this project. They say what the model would need. They do not show that any material can get there, and nothing here is evidence that a material produces energy.

![Largest passing distance against screening length for five vibration energies](../results/required/required.png)

| Kind of number | Where it applies |
| --- | --- |
| Measured | The hydride and D₂ distances, the lattice sizes, the reaction constant and the beam screening energy |
| Model output | Every required distance, rate, gain and shortfall, and the computed screening lengths |
| Assumed | The shape of the well, one vibration energy per pair, the drive, 300 K, the pair density and the hydride's vibration |

## What it would take

Each row gives the largest distance that passes at 300 K. The screening length is 0.2 Å, the strongest screening tried in the [reference scan](validation.md). Any screening length from 0.1 Å upward, including none, gives the same 1 W/cm³ distance within 0.3%. Over such short gaps the electrons have no room to act.

| Vibration of the pair | 1 W/cm³ with no drive | Average separation there | Drive repays its work |
| --- | ---: | ---: | ---: |
| 37 meV, as in PdD | 0.068 Å * | 0.42 Å | 0.0057 Å * |
| 100 meV, as in TiD₂ | 0.072 Å * | 0.28 Å | 0.0062 Å * |
| 500 meV | 0.078 Å * | 0.16 Å | 0.0069 Å * |
| 10,000 meV | 0.081 Å | 0.084 Å | 0.0086 Å * |
| Stiffens as a shrinking D₂ bond would | 0.080 Å | 0.083 Å | 0.011 Å |

\* Outside the model's range, so not a prediction. These rows keep a soft vibration at a distance where the repulsion between the nuclei should dominate. [Where the model stops](#where-the-model-stops) explains why.

The last row stiffens the well as the pair shrinks, the way a D₂ bond would if every length in it shrank together.

**In this model the undriven crystal passes long before the drive does.** With any repulsion left, a drive repays its work only when each undriven pair already fuses about 3 × 10⁴ to 2 × 10⁷ times per second. The crystal would then release at least 5 × 10¹⁴ W/cm³ with no drive, and the pairs would be gone within tens of microseconds.

The size of that rate can be checked by hand. A pair that absorbs one 100 meV quantum stays excited for about the assumed relaxation time of 1 ps. To return 0.1 eV in that time, it has to fuse about 3 × 10⁴ times per second. The model needs an undriven rate of 1.1 × 10⁵ per second at that vibration.

## How far away real materials are

| Pair | Distance (Å) | Distance ÷ 0.080 Å | Shortfall at 0.2 Å screening | Shortfall at computed screening | Shortfall with no repulsion |
| --- | ---: | ---: | ---: | ---: | ---: |
| PdD | 2.89 | 36 | 67 | 95 | passes |
| YD₂ | 2.60 | 33 | 92 | 119 | 37 |
| TiD₂, cubic | 2.22 | 28 | 84 | 94 | 28 |
| TiD₂, tetragonal | 2.20 | 27 | 83 | 93 | 27 |
| NdNiInD₁.₁₉, assumed 37 meV | 1.56 | 20 | 57 | not computed | passes |
| NdNiInD₁.₁₉, assumed 100 meV | 1.56 | 20 | 64 | not computed | 3 |
| Free D₂ molecule | 0.74 | 9 | 50 | not computed | passes, barely |

The shortfall is the number of powers of ten missing from the rate that gives 1 W/cm³. Distances are measured or taken from published cells. Shortfalls are model output. The computed screening is the shorter of the two lengths this project derived for each crystal. Among this project's 39 computed paths, including strained ones, distances run from 2.15 to 2.95 Å.

The hydride distance is 4.5752 Å × (2 × 0.6707 − 1) from the [deposited crystal structure](https://www.crystallography.net/cod/1532410.html) of NdNiInD₁.₁₉, refined from neutron diffraction by [Yartys et al. (2002)](https://doi.org/10.1016/S0925-8388(01)01638-3). [Inelastic neutron scattering on ZrV₂Hₓ](https://doi.org/10.1073/pnas.1912900117) points to 1.6 Å less directly. Most metal hydrides stay above about 2.1 Å at normal pressure.

Under extreme pressure pairs get closer. The [hydride ranking](hydrides.md) lists six phases reported at 100 GPa or more, with closest distances from 1.11 to 1.54 Å. The nearest of them, `CeD9` and `LaD10`, still fall at least 52 powers of ten short of 1 W/cm³ at screening lengths of 0.2 Å or more. The vibration of the hydride pair is our assumption, set to values used for this project's crystals. Compounds that hold whole D₂ molecules belong with the last row.

This project's [refined calculations](refined.md) replace the trial screening with computed electronic energies. Their fastest undriven rate is 3.4 × 10⁻⁹⁸ per second, 87 powers of ten below the 5.8 × 10⁻¹¹ per second that 1 W/cm³ needs.

## Could stronger screening do it instead?

Only if the electrons hid almost all of the repulsion. The screening lengths [computed for these crystals](electronic.md) run from 0.28 to 0.55 Å without strain.

| Screening length | 37 meV | 100 meV | 500 meV |
| --- | ---: | ---: | ---: |
| 0.2 Å | 0.068 Å * | 0.072 Å * | 0.078 Å * |
| 0.02 Å | 0.083 Å * | 0.092 Å * | 0.112 Å * |
| 0.01 Å | 1.48 Å | 0.81 Å | 0.40 Å |
| No repulsion | 2.93 Å | 1.46 Å | 0.66 Å |

Each entry is the largest distance that gives 1 W/cm³ with no drive.

- **A length of 0.01 Å would bring soft pairs into reach of real distances.** At 37 meV the 1 W/cm³ distance becomes 1.48 Å, just short of the closest pair at normal pressure. The six high-pressure hydrides are closer than that or nearly so, but their central vibrations are 92 meV or higher, where the limit is 0.81 Å or less. The hydride pair would need 0.0094 Å if it vibrated at 37 meV, and could not pass at 100 meV even with no repulsion. A length of 0.01 Å is about 28 times shorter than the strongest computed screening. In a simple electron gas the length falls as the sixth root of the density, so it would take about 4 × 10⁸ times more electrons per unit volume.
- **Removing the repulsion completely is just enough for PdD and not for TiD₂.** With no repulsion at all, PdD would pass 1 W/cm³ by a factor of 4. TiD₂ would still miss by 28 powers of ten, because its stiffer bonds hold the nuclei apart. PdD would still miss drive break-even by 12 powers of ten.
- **Large beam values do not close the gap.** One beam experiment on palladium fits a screening energy of [1,000 ± 250 eV](https://arxiv.org/abs/1905.03400). Read as a fixed cloud around each nucleus, that is a length of 0.014 Å. PdD would still be 17 powers of ten short of 1 W/cm³. The 1.56 Å pair would be 4 short if it vibrated at 37 meV and 20 short at 100 meV. There is [no justification](pair.md) for using a beam value this way, so this is only a what-if.

## What counts as break-even

The project's `log10_gain` divides **all** fusions in the pulse window by the drive work. That includes the fusions that would have happened anyway. The table follows one pair as the drive gets weaker. The pair has a 0.02 Å distance, a 100 meV vibration and 0.2 Å screening.

| Coupling | All fusions ÷ work | Extra fusions in the window ÷ work, one force direction | Definition used here |
| ---: | ---: | ---: | ---: |
| 0.04 | 4.1 × 10⁻⁵ | 1.7 × 10⁻⁶ | 1.2 × 10⁻⁵ |
| 0.004 | 3.9 × 10⁻³ | 5.5 × 10⁻⁶ | 1.2 × 10⁻⁵ |
| 0.0004 | 0.39 | 4.3 × 10⁻⁵ | 1.2 × 10⁻⁵ |
| 0.00004 | **39** | 4.2 × 10⁻⁴ | 1.2 × 10⁻⁵ |

- **Total gain can say yes with no useful output.** Work falls with the square of the drive while the undriven fusions stay, so every tenfold cut in the drive multiplies this gain by 100. The last row reads 39 for a drive that adds almost nothing. A weak enough drive passes at any distance, including those in real crystals.
- **Subtracting the undriven fusions is not enough.** For one direction of the force, a term proportional to the drive survives because the window closes before the motion dies out. This gain rises tenfold for each tenfold cut. With the opposite force it turns negative.
- **The definition used here removes both problems.** We run each pulse with the force in both directions, count the extra fusions until the pair has relaxed, and average. Extra fusions and work then both scale with the square of a weak drive, so the ratio settles to a fixed value. That value also does not depend on when the window closes. The drive passes when

$$
G=\frac{3.65\ \mathrm{MeV}\,\cdot\tfrac12(\Delta B_{+}+\Delta B_{-})}{\tfrac12(W_{+}+W_{-})}\ge 1 .
$$

$\Delta B_\pm$ are the fusions beyond those of an undriven pair for the two force directions, and $W_\pm$ is the positive work. The pulse window is followed step by step. The extra fusions after it come from a direct solution of the same relaxation equations. The drive is perfectly efficient, with no overhead. Any real device would need more.

Reversing the force needs no new propagator. The force enters only through matrix elements between neighbouring levels, so flipping the sign of every second level reverses it and leaves the contact amplitudes alone.

**The undriven test is separate.** It asks whether the thermal rate at 300 K gives 1 W/cm³ for 2.9 × 10²² pairs per cm³, the PdD density with each deuteron in one pair. It counts all 3.65 MeV per fusion, including energy that neutrons carry away.

## Where the model stops

Three separate limits matter.

1. **`pair.solve` accepts distances down to 0.3 Å.** For vibrations of 25 to 500 meV, no screening length of 0.02 Å or more passes either test above that. At 0.3 Å and 0.2 Å screening, the best case is more than 22 powers of ten short of 1 W/cm³ and 37 short of drive break-even. With 0.02 Å screening it is still 2.6 and 17 short.
2. **The numbers stay accurate below 0.3 Å.** We called the same solver without its input limit and checked it as described below. The results outside the limit carry `solver = extended` in the table.
3. **The physics gives out before the numbers do.** The vibration energy is an input measured for a pair at its normal distance. When the pair is squeezed, the repulsive wall raises the solved vibration energy. Once it exceeds the input by 25% we mark the point `outside`. The 25% is our choice.

For vibrations of 25 to 500 meV and a 0.2 Å screening length, the model leaves its range between 0.42 and 1.55 Å. There it is still 31 to 56 powers of ten short of 1 W/cm³ and 45 to 70 short of drive break-even. **Inside the model's range, no vibration up to 500 meV passes either test with 0.02 Å screening or weaker. This is the bound we can support.**

Below that range the stated distance also loses its meaning. At 100 meV the 1 W/cm³ point has a well centred at 0.072 Å, but the pair spreads out to an average separation of 0.28 Å. The model lets it do so because it applies the extra repulsion only inside the stated distance. A real pair would be pushed apart, so an average of 0.28 Å should not be read as close enough.

The shrinking bond avoids that problem. It passes 1 W/cm³ at 0.080 Å with a vibration near 11,000 meV, about 28 times that of D₂. It reaches drive break-even at 0.011 Å with a vibration near 220,000 meV, just inside the 25% limit. Bare repulsion at 0.08 Å amounts to 180 eV, against 4.7 eV for the whole D₂ bond.

## Numerical checks

We tested 16 points, including the shortest distances and highest vibrations in the tables. Shifts are in powers of ten.

| Check | Largest shift in the undriven rate | Largest shift in the drive result |
| --- | ---: | ---: |
| Half the radial step | 0.000002 | 0.000003 |
| Twice the levels | 0.0000007 | 0.000002 |
| 40% fewer levels | 0.006 | 0.007 |
| 160 steps per cycle instead of 40 | not affected | 0.002 |
| Radial step, levels and time steps refined together | 0.000002 | 0.002 |
| Second solver, three lowest levels | 0.000003 | not tested |

- **The second solver uses a different numerical method.** It integrates the wave equation outward and inward with adaptive steps and matches the two halves. It does not check the drive.
- **One soft case needed more levels.** With 40 levels, the 25 meV pair without repulsion came out 0.6% too close. The solver now doubles the levels until the highest ones carry less than a millionth of the rate.
- **The model's own error checks stay small.** Energy balances to within 10⁻¹³ eV and total probability to within 2 × 10⁻¹³. No occupation turns negative.
- **The solver works well below 0.3 Å.** That shows the equations are solved correctly there. It does not show that the equations describe a real pair at that distance.
- **The search can miss a narrow window.** It walks inward in steps of at most a factor of 1.8, so a passing range narrower than one step would not be found.

## What limits confidence

- **One pair, one coordinate, a rigid lattice.** The model has no exchange of energy with neighbours beyond a simple bath, no electronic response to the squeezed pair and no hopping.
- **The well shape is assumed.** Between the measured minimum and contact, the potential is a spring plus a screened repulsion. D₂ gives one test. With its measured distance and vibration and no screening, the pair model gives a rate of 10⁻⁶⁴·⁴ per second. The [molecular potential](molecule.md) gives 10⁻⁶³·⁷.
- **The drive is a formula.** The standard pulse has coupling 0.04 and 10 cycles. The [sensitivity table](../results/required/sensitivity.csv) varies phase, strength, damping and temperature for three wells. The drive distance stays between 0.0039 and 0.0093 Å. Relaxation matters most, because a pair that stays excited longer has more time to fuse. Ten times slower relaxation raises the distance by 34 to 38%.
- **Pair density and temperature move the undriven answer.** Ten times more or fewer pairs changes the 1 W/cm³ distance by 8 to 12%. Temperature has almost no effect with 0.2 Å screening or none. With 0.01 Å screening and a 37 meV vibration, the distance runs from 1.2 Å at 100 K to 1.9 Å at 600 K.
- **Holding the pair there is free.** Neither test charges for the energy or pressure needed to keep nuclei this close.
- **Depletion is ignored.** Each window sees fewer than 0.003 fusions per pair, so this does not affect the tables. At drive break-even the pairs would be gone within tens of microseconds.

The [break-even study](breakeven.md) in this project reached a similar distance another way. It shrinks a D₂ molecule by giving it heavier electrons and finds 1 W/cm³ at an average separation of 0.086 Å. The shrinking-bond row here averages 0.083 Å. The two share the same radial solver and use different potentials, so they agree on the scale without being fully independent.

## Reproduce it

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.required.study --jobs 2
python -m cf.required.figure
python -m pytest -q tests/test_required.py
```

The study took about 50 minutes with two workers on a heavily loaded machine. It saves each finished row under `run/required` and continues from there if interrupted. [`cf.required.model`](../src/cf/required/model.py) holds the definitions, [`cf.required.checks`](../src/cf/required/checks.py) the second solver and [`cf.required.study`](../src/cf/required/study.py) the tables. The [results guide](../results/required/README.md) explains the files.
