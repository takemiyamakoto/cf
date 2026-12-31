# Could sound squeeze the whole metal at once?

The driven crystals in this project shake one pair of deuterons at a time. Could a sound wave at resonance press the whole piece of metal together instead?

**No. The metal gives way long before the deuterons are close enough.** The strongest resonance we can justify for hard palladium brings neighboring deuterons from 2.89 to 2.87 Å. Useful fusion needs [about 0.07 to 0.08 Å](required.md), so they stay 34 to 43 times too far apart. In our calculated rates, squeezing also slows fusion in every crystal. [Microwaves do worse still](#why-not-microwaves).

![Deuteron spacing in palladium deuteride under sound, and the change of the fusion rate with strain](../results/sound/sound.png)

**The rates here are from the rigid archive.** They come from [results/refined](../results/refined/README.md) as of commit `ecf6358`, which holds every other atom still. The project's calculation with moving neighbors had no finished rates when this page was written on 31 December 2026, so this page quotes none. The spacings, wavelengths and pressures do not depend on it.

## Why moving together does not help

Fusion depends on the gap between two neighbors, not on how far they travel. In a long wave, neighbors travel almost in step, like two people on the same train. This table drives palladium as hard as its strongest resonance allows.

| Sound | Wavelength in PdD | Deuteron spacings in one wave | Each atom moves by | The gap changes by |
| --- | ---: | ---: | ---: | ---: |
| 20 kHz | 22 cm | 760 million | 0.23 mm | 0.019 Å |
| 1 MHz | 4.4 mm | 15 million | 4.6 µm | 0.019 Å |
| 1 GHz | 4.4 µm | 15,000 | 46 Å | 0.019 Å |

At 20 kHz each atom moves about 2 million Å, and the gap changes by 0.019 Å. Raising the frequency at the same strain shrinks the movement and leaves the gap change the same. What counts is the strain, which is the share by which each length shrinks, and the metal limits that.

Neighbors move against each other only when the wave is about two spacings long, 5.8 Å in PdD. That is the kind of vibration this project [already drives](waves.md). Its best energy return in the rigid archive is 3.3 × 10⁻¹⁰⁰.

## How far sound can squeeze

Resonance builds a strong wave from a weak push, so the source is not the limit. The metal is. These rows are for PdD, with every length shrinking by the same share.

| Squeeze | Kind | Every length shrinks by | Pressure needed in PdD | Deuteron spacing |
| --- | --- | ---: | ---: | ---: |
| Soft palladium bar at its yield point | Can ring | 0.05% | 0.2–0.3 GPa | 2.886 Å |
| Hard palladium bar at its yield point | Can ring | 0.41% | 2.1–2.6 GPa | 2.876 Å |
| Center of a hard palladium ball | Can ring | 0.66% | 3.4–4.3 GPa | 2.869 Å |
| Giant laser pulse | Passes once | 1% | 5.2–6.7 GPa | 2.859 Å |
| Ten percent | For scale | 10% | 97–163 GPa | 2.60 Å |
| **Needed for 1 W/cm³** | | **97–98%** | | **0.07–0.08 Å** |

- **A bar cannot be squeezed evenly.** Sound in a bar shortens it along one direction while the sides bulge out. We still shrink every length by the full amount, which overstates the squeeze. A wave that squeezes in one direction changes the gap by a third as much on average.
- **A ringing ball comes closest to squeezing everything.** Its center feels equal pressure from all sides, which does not make metal yield. The first place to yield lies farther out. That lets the center shrink 1.6 times as much as the bar, and only the center.
- **The laser pulse is not a resonance.** [Temnov et al. (2013)](https://arxiv.org/abs/1207.6757) measured a 1% squeeze lasting a few picoseconds, in gold films 120 to 220 nm thick and along one direction. The gold carried about 2.3 GPa. The pressure in the table is what PdD would need for an even 1% squeeze.
- **Shock waves squeeze harder, but not enough.** They also pass once and usually wreck the sample. Even 10% leaves the deuterons more than 30 times too far apart.
- **The needed density is that of a dead star.** Shrinking PdD until its deuterons are close enough gives 420,000 to 870,000 g/cm³. A [white dwarf the size of Earth](https://imagine.gsfc.nasa.gov/science/objects/dwarfs2.html) has about 1,000,000 g/cm³.

### Where the strength comes from

**Pure palladium stands in for PdD.** We found no strength for PdD or for palladium that still holds its hydrogen. A [NASA report from 1971](https://ntrs.nasa.gov/citations/19710009536) tested palladium wire at different hydrogen contents, but its server did not respond and we have not read it.

| Palladium | Yield stress | Source |
| --- | ---: | --- |
| Annealed | about 60 MPa **(used)** | [Craft (2023)](https://doi.org/10.3390/hydrogen4020017), read from a figure |
| Annealed, then loaded with hydrogen and emptied | up to about 250 MPa | Same source |
| Hard-drawn wire | 350 ± 20 MPa | [Beeri and Dunand (2009)](https://doi.org/10.1016/j.msea.2009.05.048) |
| Heavily drawn, then loaded and emptied | 450–500 MPa **(500 used)** | Goltsov, cited by Beeri and Dunand |
| Loaded and emptied under tension | 760 MPa, inferred from a formula | Beeri and Dunand (2009) |

- **The choice barely matters.** At 760 MPa the ball's center would shrink by 1.0%, to 2.86 Å.
- **The limit is generous.** These are single pulls. Metal usually cracks at a lower stress when the load repeats for millions of cycles.
- **Stiffness is also from pure palladium.** We use a [Young's modulus of 121 GPa and a Poisson's ratio of 0.39](https://www.webelements.com/palladium/physics.html). Crystal constants [measured for PdH₀.₆₆](https://doi.org/10.1103/PhysRevB.20.1339) give about 140 GPa when we average them over directions. A stiffer metal would shrink less.
- **An earlier version used a manufacturer's data sheet** with 65 and 400 MPa. Its page was offline, so we replaced those values with ones we could check.

## What the wave does to fusion

A sound wave squeezes for half of its cycle and stretches for the other half. The [refined study](refined.md) has rates for every crystal at −2%, 0 and +2% strain, so we can follow the rate through a whole wave.

| Crystals | Squeezed by 2% | Stretched by 2% |
| --- | ---: | ---: |
| PdD and PdD₀.₇₅ | 3,400–4,200 times slower | 3,600–4,300 times faster |
| Titanium, zirconium and yttrium | 3–11 times slower | 4–14 times faster |

**Squeezing slows fusion because the pair is held more tightly.** It then swings less, and the two nuclei meet less often. Stretching loosens it: in PdD the calculated vibration softens from 35 meV at rest to 24 meV at +2%. The stretching half of the wave wins, so sound does raise the average rate, but only a little.

| Wave | Slowest moment | Fastest moment | Average over the wave | Still short of 1 W/cm³ by |
| --- | ---: | ---: | ---: | ---: |
| Hard palladium bar, 0.41% | 5.6 times slower | 5.6 times faster | 1.9 times faster | 89 powers of ten |
| Center of a hard ball, 0.66% | 16 times slower | 16 times faster | 4.0 times faster | 89 powers of ten |
| 1%, if it could ring | 65 times slower | 66 times faster | 13 times faster | 89 powers of ten |
| 2%, the edge of the calculated range | 4,200 times slower | 4,300 times faster | 610 times faster | 88 powers of ten |

The middle columns are for PdD, which responds most. The last column uses the average rate of the bond that comes closest. That is one of the TiD₁.₅ bonds up to 1%, and PdD at 2%. The palladium strains are applied to every crystal for comparison. We did not look up the strength of the others.

**The best energy return is about 6 × 10⁻⁸⁸ for a wave that palladium can carry.** It would be 2 × 10⁻⁸⁷ if a crystal could ring at 2%. Here we count only the extra fusions and only the sound energy lost as heat. We assume a 20 kHz wave that rings for about 160 million cycles on its own, a deliberately generous value. A crystal that rang ten times longer would return ten times more.

## Why not microwaves?

**Microwaves hardly enter the metal, and they push neighboring deuterons the same way.** This table is for PdD.

| Microwave | Fades to about a third within | Reflected | Swings of a deuteron pair in one swing of the wave |
| --- | ---: | ---: | ---: |
| 2.45 GHz, a kitchen oven | 3.3–4.7 µm | 99.95–99.97% | 3,500 |
| 30 GHz | 1.0–1.4 µm | 99.8–99.9% | 280 |
| 300 GHz, the top of the range | 0.30–0.43 µm | 99.5–99.6% | 28 |

- **Nearly everything bounces off.** The small rest turns into heat close to the surface.
- **The gap hardly notices.** Deuterons carry equal charges, so the field pushes both in the same direction. It fades over at least 1,000 deuteron spacings, so the pushes on two neighbors differ by less than 0.2%.
- **Microwaves are too slow for the pair's own resonance.** The calculated vibration in PdD is 35 meV, or 8.5 THz. That is infrared, far above any microwave.
- **They press weakly.** A fully reflected beam of 1 MW/cm² presses with only 67 Pa. Pressing directly as hard as the strongest resonance squeezes, 3.4 to 4.3 GPa, would take 5 to 6 × 10¹³ W/cm². At 2.45 GHz the surface would soak up about 2 to 3 × 10¹⁰ W/cm² of that as heat, which would destroy it.
- **Pulsed microwaves could make the metal ring.** That is another way to make sound, so the metal's strength sets the same limit: 2.87 Å.

Microwaves are useful in hot fusion, where the fuel is a thin, hot gas. The ITER reactor is designed to [heat its fuel with 170 GHz waves](https://fusionforenergy.europa.eu/news/the-eu-design-of-the-gyrotron-for-iter-is-pre-validated-by-f4e/). There heat does the work, not squeezing a solid.

The ranges run from the [resistance of pure palladium](https://www.webelements.com/palladium/physics.html), 10.8 × 10⁻⁸ Ω m, to twice that. Palladium deuteride peaks at [about twice the resistance of pure palladium](https://www.newenergytimes.com/v2/library/2004/2004ScaramuzziF-GasLoading.pdf) at room temperature, near 0.75 deuterium atoms per palladium.

## Where squeezing everything does work

- **Laser fusion crushes a whole fuel pellet at once.** It works because the fuel also gets extremely hot and only has to hold together for an instant. One shot has [returned more energy than the laser delivered](breakeven.md).
- **Collapsing bubbles focus sound into a tiny spot.** This is the opposite of spreading it through the metal. [Our simulated bubbles](cavitation.md) fuse far too little to pay back their energy. A claim of fusion in such bubbles [was not reproduced by independent groups](https://spectrum.ieee.org/bubble-fusion-research-under-scrutiny), and a university inquiry later [cited its lead scientist](https://physicstoday.aip.org/news/bubble-fusion-scientist-disciplined) for two cases of research misconduct.

## What limits confidence

- **The spacing result is safe.** It rests on measured lattice sizes and strengths. An error of ten times in the strain would still leave the deuterons more than 30 times too far apart.
- **The other atoms are held still in the rates.** We do not know yet how moving neighbors change the effect of strain, so that trend needs a new check once those rates exist.
- **The palladium rates have not settled.** On the last refinement of the momentum grid they changed by up to 6.2 times. The strain factors in the table changed by less than 9%, because all three strains shift together.
- **The calculated PdD is stiffer than measured.** We get a bulk modulus of 203 GPa. [Measurements](https://www.osti.gov/servlets/purl/977845) on crystals with 0.58 to 0.75 hydrogen, deuterium or tritium atoms per palladium give roughly 163 to 180 GPa, read from a figure. The pressure ranges cover both.
- **The calculated crystal is not quite at rest.** We use the measured cell size, but the electronic energy is lowest when every length is 1.2% larger. In the model this is a built-in pressure of 7.4 GPa. The pressures above are the extra needed on top of it.
- **The wavelengths are good to about 20%.** They use the bulk sound speed of 4.4 km/s. Depending on the shape of the metal, sound in PdD travels at about 3.6 to 5.1 km/s.
- **The rates assume an even squeeze.** The archive has no crystals squeezed along one direction only.
- **The pair keeps up with the wave.** Even at 1 GHz a pair in PdD vibrates thousands of times during one wave.

## Method

The [code](../src/cf/energy/sound.py) uses only archived results.

1. **Stiffness.** A parabola through the archived electronic energies at three strains gives the bulk modulus $K$. With the density $\rho$, the sound speed is $\sqrt{K/\rho}$.
2. **Pressure and stored energy.** Both come from the third-order Birch–Murnaghan equation of state. The pressure range covers $K$ from 163 to 203 GPa and a pressure derivative of $K$ from 4 to 6.
3. **Largest strain.** A bar reaches its yield stress $Y$ at a strain of $Y/E$, with Young's modulus $E$. The ball vibrates in its lowest in-and-out mode, with displacement $j_1(kr)$ and a free surface. Its center reaches $Y/(6G\max|j_2(kr)|)$ when the von Mises stress first equals $Y$, with shear modulus $G$.
4. **Change of the gap.** For neighbors a distance $d$ apart and a wavelength $\lambda$, it is $2\sin(\pi d/\lambda)$ times the largest movement of an atom. At a strain $\varepsilon$ the movement is $\varepsilon\lambda/2\pi$.
5. **Average rate.** We fit a parabola to $\log_{10}$ of the undriven rate at 300 K and average the rate over $\varepsilon\sin\theta$ for a full cycle. Amplitudes above 2% are refused.
6. **Energy return.** The extra fusions in one cycle release 3.65 MeV each. The wave loses $2\pi E_s/Q$ in the same time, with stored energy $E_s$ and an assumed quality factor $Q=10^9$.
7. **Microwaves.** For resistivity $\rho_e$ and frequency $f$, the field fades over $\sqrt{\rho_e/(\pi f\mu_0)}$, and the metal absorbs a share $4\sqrt{\pi f\varepsilon_0\rho_e}$. A reflected beam of intensity $I$ presses with $2I/c$.

```sh
python -m cf.energy.sound --out results/sound
```

| File | Content |
| --- | --- |
| [squeeze.csv](../results/sound/squeeze.csv) | Spacing, pressure, energy and density for each squeeze |
| [waves.csv](../results/sound/waves.csv) | Wavelengths, movement of the atoms and change of the gap |
| [microwaves.csv](../results/sound/microwaves.csv) | Depth, absorbed share and push of microwaves in PdD |
| [rates.csv](../results/sound/rates.csv) | Rate during the wave and energy return for all 13 bonds |
| [source.csv](../results/sound/source.csv) | Checksums of the 41 archived files behind these tables |
