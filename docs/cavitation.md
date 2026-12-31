# Could microwaves make bubbles that fuse deuterium?

A bubble in water collapses violently, and the gas inside flashes hot. Could microwaves make such bubbles in heavy water, and would the deuterium inside fuse?

**Microwaves can make the bubbles, but we found no bubble that would pay for itself.** In our simulation, the gas in a 1 mm bubble at normal pressure reaches about 16,000 K. If all of it heats equally, one collapse in 10⁶⁰ would fuse a single pair. A shock wave inside the bubble [heats a speck at the center much more](#experiment-5-add-a-shock-wave), and our finest run then gives about one fusion in 500 billion collapses. That number is rough, because the hottest part is only about two molecules wide.

![Hottest temperature and number of fusions for measured and simulated bubbles](../results/cavitation/cavitation.png)

**These are computer experiments.** Nobody ran a microwave source for this page.

## Experiment 1: make a bubble

Microwaves can make a bubble in two ways.

- **Boil the water.** This works, but it is wasteful. Boiling heavy water takes at least 13 times more energy than the collapse gives back.
- **Hit it with a short pulse.** Sudden heating makes the water expand and sends out a pressure wave. When the wave reflects off a free surface, it pulls the water apart.

| Pull on the water | Warms the water by | Power it must absorb |
| --- | ---: | ---: |
| 1 bar | 0.2 K | 0.14 MW/cm² |
| 10 bar | 2 K | 1.4 MW/cm² |
| 300 bar, where [very clean water gives way](https://arxiv.org/abs/2501.19039) | 65 K | 40 MW/cm² |

The power is the same at every microwave frequency. Water with small gas bubbles or dirt gives way at a much weaker pull. Air sparks at about 1.2 MW/cm², so stronger pulses need a vacuum or another gas in front of the water.

## Experiment 2: let it collapse

Each row changes one setting of a 1 mm bubble in heavy water at 1 bar and 25 °C, with 4 Pa of deuterium gas inside besides the steam.

The gas heats equally everywhere in this experiment.

| Bubble | Hottest moment | One fusion in this many collapses |
| --- | ---: | ---: |
| **1 mm, the starting point** | **16,000 K** | **10⁶⁰** |
| 0.01 mm | 8,600 K | 10⁸⁴ |
| 1 cm | 19,000 K | 10⁵¹ |
| 10 cm | 21,000 K | 10⁴⁵ |
| Water near freezing | 20,000 K | 10⁵⁴ |
| 10 times less gas | 31,000 K | 10⁴⁶ |
| 100 times more gas | 8,300 K | 10⁷⁴ |
| Water at 100 bar | 100,000 K | 10²⁶ |
| Water at 1,000 bar | 180,000 K | 3 × 10¹⁹ |
| Favorable mix: 1 cm, 100 bar, near freezing, 10 times less gas | 190,000 K | 2 × 10¹⁶ |
| Nothing cools the gas (not realistic) | 970,000 K | 4 million |

**High water pressure helps most, and it is still far from enough.** The favorable mix returns 10⁻³⁰ of the energy in the bubble.

**Electrons cannot rescue it.** Electrons around two nuclei weaken their repulsion. With the largest boost two electrons could give, the 1 mm bubble still needs about 2 × 10⁴³ collapses for one fusion.

## Experiment 3: keep the microwaves on

Could microwaves add heat at the hottest moment? At the power where air sparks, they add at most 0.001% to the heat of the gas at 2.45 GHz, and 0.15% at 300 GHz. The hot bubble is less than 10 micrometers wide and stays hot for about 2 nanoseconds.

## Experiment 4: a perfect collapse

Real bubbles might focus their energy better than our model. So we also asked what a perfect bubble could do. All of its energy heats a tiny ball of pure fuel, ten times denser than in heavy water. No heat or light escapes until the ball flies apart.

| Perfect bubble | Fuel | Fusions in one collapse | Energy returned |
| --- | --- | ---: | ---: |
| 1 mm at 1 bar | Deuterium | 10,000 | 0.0014% |
| 1 cm at 1 bar | Deuterium | 100 million | 0.014% |
| 1 mm at 1 bar | Deuterium and tritium | 530,000 | 0.36% |
| 1 cm at 1 bar | Deuterium and tritium | 5 billion | 3.6% |

A perfect 1 mm bubble would give neutrons that a detector could see, but it would not pay for itself. Paying back its energy at 1 bar would take a perfect bubble 70 m in radius with deuterium, or 28 cm with tritium. Boiling the water to make the bubble costs another factor of 13.

## Experiment 5: add a shock wave

The bubble wall falls inward faster than sound travels in the gas. That can start a shock wave, which grows stronger as it closes in on the center. We cut the gas into thin shells and followed each one, together with the water around it.

![Temperature from the center to the wall of a 1 mm bubble at its hottest moment](../results/cavitation/shock.png)

| 1 mm bubble at 1 bar, cut into | Center | Average | Fusions in one collapse |
| --- | ---: | ---: | ---: |
| No shells, all gas heated equally | 16,000 K | 16,000 K | 10⁻⁶⁰ |
| 50 shells | 140,000 K | 14,000 K | 10⁻³¹ |
| 100 shells | 810,000 K | 14,000 K | 10⁻¹⁷ |
| 200 shells | 1.7 million K | 14,000 K | 2 × 10⁻¹⁴ |
| 400 shells | 2.8 million K | 14,000 K | 3 × 10⁻¹³ |
| 800 shells | 4.5 million K | 14,000 K | 2 × 10⁻¹² |

**The shock helps enormously, but only in a speck.** At the hottest moment, only the inner 0.3 nanometers pass a million kelvin. That is about 1,800 of the bubble's 4 trillion molecules. The rest of the gas stays near 14,000 K.

**The number of fusions is a rough estimate.** Several things could move it by many powers of ten.

- **It has not settled.** Going from 400 to 800 shells still raises it 7 times, down from 15 times in the step before.
- **The hot spot is too small for the method.** The code treats gas as a smooth fluid, but the part above a million kelvin is only about two molecules wide. The gas at the very center is packed about 4,500 times denser than liquid deuterium, far past the range of our formulas.
- **The start matters little, if it is early.** Starting the shells at a radius of 0.25 or 0.54 mm gives the same power of ten. Starting at 0.07 mm gives thousands of times more fusion, but only because warm gas then meets a cold wall all at once.
- **The squeezed gas matters most.** Making the packed molecules 20% smaller or 25% larger changes the number of fusions by up to 100 times. An earlier version of the code treated molecules as hard balls, as Experiment 2 does. It gave only about 10⁻⁴⁹ with 100 shells. We did not keep that version, because it did not conserve energy at high pressure.
- **A real bubble is not perfectly round.** Any dent spreads the shock before it reaches the center.

**Water under high pressure is beyond this model.** The simulation fails for the favorable mix at 100 bar and for the 1 mm bubble at 1,000 bar, because the gas and water are squeezed far past the range of their formulas. At 10 bar it still runs and gives about 10⁻⁹ fusions in one collapse with 200 shells. We cannot say how many pairs a shock would fuse at higher pressure. Experiment 4 still sets the limit: even a perfect collapse of the favorable mix returns 0.07% of its energy with deuterium.

**A published simulation is close for the average gas.** [Moss and others (1995)](https://www.osti.gov/servlets/purl/108177) found no shock and about 0.5 eV in a small bubble of pure deuterium. In a similar bubble our gas averages 0.5 eV. Our center gets hotter, 0.8 eV with 100 shells and 1.7 eV with 200, so a weak shock does reach it. They found that heavy steam can help a shock form, and that an extra pressure spike of 5 bar could give about one neutron in a billion flashes. We did not test either one.

## How this compares with real bubbles

**The model runs hotter than measured bubbles, which favors fusion.** [Laser-made bubbles](https://arxiv.org/abs/1709.04903) of 1.5 to 6 mm in ordinary water measured 7,000 to 11,500 K. In the same conditions our model gives:

| Share of steam molecules that condense when they hit the wall | Hottest moment |
| --- | ---: |
| 100% **(used)** | 16,000–21,000 K |
| 40% | 12,000–14,000 K |
| 10% | 4,500–5,300 K |

Argon bubbles in sulfuric acid have [passed 15,000 K](https://physicstoday.aip.org/news/evidence-for-a-plasma-inside-a-sonoluminescing-bubble). The same article mentions an indirect estimate of a million degrees for xenon bubbles in water. Even that would not reach one fusion per collapse in our 1 mm bubble.

**Claims of bubble fusion have not held up.** A [search in deuterated acetone](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.98.064301) set a limit 10,000 times below the neutron signal reported earlier. A [separate analysis](https://arxiv.org/abs/physics/0603060) found that the reported spectrum matched a laboratory californium source and not deuterium fusion.

## What limits confidence

- **The temperatures are rough.** The bubble wall moves at up to 13 times the speed of sound in water, but the equation is meant for slower walls.
- **The gas is treated as uniform in Experiments 2 and 3.** A shock wave makes the center much hotter, as Experiment 5 shows.
- **Most simplifications make the gas too hot.** The bubble stays perfectly round, and no energy goes into making light. Only Experiment 5 counts the energy that breaks molecules and frees electrons.
- **Two inputs of Experiment 2 are uncertain.** Doubling or halving the heat conduction or the size of the molecules changes the peak temperature by 10% or less, and the number of fusions by up to 300 times. That is small next to a gap of 10⁶⁰.
- **The pulse uses ordinary water.** Heavy water expands less when warmed near room temperature, so it would need more power.
- **We found no measurement of microwave pulses making bubbles in heavy water.** One [conference abstract](https://mhsrs.health.mil/MHSRS/download/downloadabstractfile/6070) simulates the effect in ordinary water at 10.5 GHz.

## Method

The [bubble code](../src/cf/energy/cavitation.py) runs the first four experiments. The [shock code](../src/cf/energy/shock.py) runs the fifth, with its [solver in C++](../src/cf/energy/shock.cpp).

1. **Pulse.** Absorbed heat $H$ per volume gives a pressure $\Gamma H$, with $\Gamma=0.11$ for water at room temperature. The pulse must end before sound at speed $c$ leaves the heated layer. That needs an intensity of $pc/\Gamma$ for a pressure $p$.
2. **Collapse.** The Keller–Miksis equation moves the wall. The gas follows the van der Waals law, loses heat through a thin layer at the wall and exchanges steam with the water by the Hertz–Knudsen law.
3. **Fusion.** The [Bosch–Hale fit](../src/cf/energy/fuels.py) gives the rate. Below its range we extend its smooth nuclear factor to zero energy. The screening limit is 51.8 eV, the energy two electrons gain when two deuterium atoms merge into one helium atom.
4. **Microwaves during the collapse.** A small conducting ball in a field $E$ absorbs at most $2\pi a^3\omega\varepsilon E^2$ times about 0.75, for radius $a$, angular frequency $\omega$ and permittivity $\varepsilon$ of water.
5. **Perfect collapse.** Ions and electrons share the energy. The ball holds together until sound crosses its radius.
6. **Shock wave.** Each gas shell keeps its mass. Shocks are spread over a few shells by the von Neumann–Richtmyer method. Heat conduction and friction follow kinetic theory for the gas and the Spitzer formulas for the plasma. Molecules break up and lose electrons by the Saha equation. Packed molecules push back along a Vinet curve ($V_0=25.433$ cm³/mol, $K_0=0.162$ GPa, $K_0'=6.813$). Such a curve is [fitted to data up to 119 GPa and is too soft above 500 GPa](https://arxiv.org/abs/1010.3392). Near 125 GPa ours agrees within 5% with the computed curve in that paper. The water follows the Tait equation. A 1 mm run starts when the bubble has shrunk to a radius of 0.25 mm.

The shock solver is tested on two problems with known answers: [a cold gas falling on its center](../tests/test_energy_shock.py), which must pile up 64 times, and a [converging shock](https://arxiv.org/abs/2106.04971), which must speed up at a known rate.

Heavy-water data come from [Engineering ToolBox](https://engineeringtoolbox.com/heavy-water-thermodynamic-properties-d_2003.html) and [Wikipedia](https://en.wikipedia.org/wiki/Heavy_water).

```sh
python -m cf.energy.cavitation --out results/cavitation
python -m cf.energy.shock --out results/cavitation
```

| File | Content |
| --- | --- |
| [pulses.csv](../results/cavitation/pulses.csv) | Pull, warming and power of a microwave pulse |
| [collapse.csv](../results/cavitation/collapse.csv) | Temperature, size, timing and fusions for all 16 bubbles |
| [benchmark.csv](../results/cavitation/benchmark.csv) | The model in the conditions of the measured bubbles |
| [heating.csv](../results/cavitation/heating.csv) | Heat that microwaves can add at the hottest moment |
| [perfect.csv](../results/cavitation/perfect.csv) | Best possible energy return |
| [shock.csv](../results/cavitation/shock.csv) | All shock runs, with their shells, starts and energy errors |
| [shock_profile.csv](../results/cavitation/shock_profile.csv) | The 1 mm bubble from center to wall at its hottest moment |
