# How far is each approach from break-even?

**The driven crystals are nowhere near break-even, and driving them harder does not close the gap.** The best standard pulse returns 3.3 × 10⁻¹⁰⁰ of the energy it receives. Break-even needs a gain of 1, where gain is fusion energy divided by energy supplied.

Closing the gap takes collisions at thousands of electronvolts, preferably between deuterium and tritium, and many chances to collide before that energy is lost. One laser experiment has passed a gain of 1 this way, counting only the laser light delivered to its target.

![Gain of ten routes on a logarithmic scale, with break-even marked](../results/breakeven/gap.png)

## The gap

| Route | Gain | Short of 1 by | Kind of number | Input counted |
| --- | ---: | ---: | --- | --- |
| Driven crystal, best standard pulse | 3.3 × 10⁻¹⁰⁰ | 3 × 10⁹⁹ | Calculated | Drive work on the pair |
| Driven crystal, hardest drive tried | 2 × 10⁻⁶⁷ | 5 × 10⁶⁶ | Calculated, outside the model's range | Drive work on the pair |
| Driven crystal, any nuclear behavior inside 50 fm | below 1.2 × 10⁻⁵² | 8 × 10⁵¹ | Limit for the tested pulses only | Drive work on the pair |
| 30 keV deuterium beam into palladium, 2025 | 4.1 × 10⁻¹⁰ | 2 × 10⁹ | Inferred from measured neutrons | Beam power |
| Deuteron beam into cold deuterium, 9.8 MeV | 1.1 × 10⁻³ | 900 | Calculated | Beam energy |
| Deuteron beam into cold tritium, 190 keV | 8.3 × 10⁻³ | 120 | Calculated | Beam energy |
| Muon catalysis in D–T | 0.53 | 1.9 | Measured yield, assumed muon cost | Making the muon |
| One D–D collision, random spins | below 0.54 | 1.8 | Limit | Collision energy |
| National Ignition Facility, D–T, April 2025 | 4.1 | passed | Measured | Laser light on target |
| One D–T collision, random spins | below 164 | limit passes 1 above 10.3 keV | Limit | Collision energy |

These gains count different inputs, so compare their scale and not their digits. None of them includes the electricity that runs the equipment. The [full table](../results/breakeven/gap.csv) lists every number with its source and conditions.

## Why the crystal route falls short

**The nuclei stay too far apart.** Neighboring deuterons in the reference crystals sit at least 2.2 Å apart. To give 1 W/cm³ with no drive at all, each pair in PdD would have to fuse 5.8 × 10⁻¹¹ times per second. In a thought experiment that shrinks a D₂ molecule by making its electrons heavier, that rate needs an average separation of 0.086 Å and electrons 9.2 times their real mass. An ordinary D₂ molecule averages 0.76 Å.

**The pulse is tiny on a nuclear scale.** The best pulse supplies 0.00069 eV per pair. One free D–T collision cannot pay for itself below 8.2 keV even with perfect aim and ideal spins, which is 12 million times more. For D–D the figure is 59 keV.

**The best pulse does almost nothing.** Without the drive, 95% of the fusions credited to it would still happen, at the same negligible thermal rate.

**Hard driving helps, but far too little.** The strongest force the model accepts, in two pulses of 40 cycles, reached 2 × 10⁻⁶⁷ in TiD₁.₅ and put 4.5 eV into each pair. The computed potential for stretching that pair ends at 0.16 eV. Everything above it is an extrapolated wall in a rigid lattice, so this number shows a trend and predicts nothing about a real crystal. The gain was still rising with pulse length when we stopped.

**Lighter pairs help, but not enough.** Replacing one deuteron in each pair with a proton raises the gain by 13 to 15 powers of ten on all 39 paths. The best standard pulse then returns 1.8 × 10⁻⁸⁶, still 86 powers of ten short. That figure is an upper estimate, because the model lets the unequal pair slide off its midpoint at no cost. Holding the midpoint fixed lowers it to 1.0 × 10⁻⁹¹. The [isotope study](isotopes.md) covers every crystal.

**A high gain can also mean almost no output.** Cutting the PdD drive tenfold raises its gain a hundredfold, because the work falls and the thermal fusions stay. The fusion power of the best standard pulse is about 6 × 10⁻⁸⁸ W/cm³. A useful source needs a gain above 1 and useful power at the same time.

**One experiment has limited the rate directly.** A [search for neutrons from deuterium-loaded palladium](https://www.ans.org/pubs/journals/fst/article-29709/) measured fewer than 3.6 × 10⁻²⁴ fusions per second per pair in the neutron branch, at 98% confidence. If the other branch is equally likely, that caps the undriven power of such electrodes near 10⁻¹³ W/cm³, about 8 × 10¹² times below 1 W/cm³.

## What closes the gap

1. **Collision energies of several keV or more.** The chance of crossing the repulsion between nuclei rises steeply with energy. For D–T, the one-collision limit grows from 4 × 10⁻¹⁰ at 1 keV to 45 at 30 keV.
2. **Tritium.** D–T releases 4.8 times the energy of D–D and reacts far more readily. With random spins, one D–D collision cannot repay its own energy anywhere in the fitted range. For D–T the limit passes 1 at 10.3 keV.
3. **Many chances to collide.** In a cold target the beam gives its energy to electrons long before most ions fuse. That holds even with no metal atoms present, and it keeps the calculated gain below 1%. The fuel's electrons must be hot too, so that ions keep their energy for longer.
4. **Or a cheaper muon.** A muon is 207 times heavier than an electron and pulls a pair correspondingly closer. It must cause 284 D–T fusions to repay the 5 GeV it costs. A 1986 experiment saw [150](https://www.osti.gov/biblio/5934980).

Electron screening in metals is not enough. At 800 eV, near the [top of the range reported for D–D](https://arxiv.org/abs/1905.03400), it multiplies the cold-target gain by 3.6 at 10 keV, where the gain is only 3 × 10⁻⁹. It adds 7% at 100 keV and lifts the best D–T gain from 8.3 × 10⁻³ to 8.6 × 10⁻³.

**Hot electrons work only in clean fuel.** Once the heat that keeps the electrons hot is counted as input, a steady, clean D–T plasma can still reach a gain of 1. It needs an electron density times confinement time of at least 1.6 × 10¹⁹ s/m³. That is an optimistic minimum, because measured tokamak shots needed 2 to 5 times the model's value for the same gain. At a gain of 1, only about a third of the electricity used comes back.

**The metal in these crystals rules them out as that fuel.** Turned into plasma, TiD₂ holds about 5 times too much metal, ZrD₂ about 16 times and PdD about 40 times. That holds with unlimited confinement and with the deuterium swapped for a D–T mixture. The [power balance](hot_dt.md) gives the method and limits.

## What this cannot rule out

- **The crystal numbers belong to one model.** It follows one pair in a rigid lattice, and its [electronic grids have not converged](../results/refined/README.md). The 1.2 × 10⁻⁵² limit covers the tested crystals, pulses and work budgets. It does not cover other materials, stronger drives or many pairs acting together.
- **The collision limits cover one meeting of two free nuclei.** They do not limit a plasma, where a pair that misses keeps its energy and tries again. Attraction from surrounding electrons can add to the collision energy inside a solid.
- **The neutron search covers its own electrodes.** It would miss a reaction that makes no neutrons. We read its abstract, which does not say how pairs were counted.
- **The heavier electrons are a thought experiment.** They show how close is close enough. No material supplies them.

No calculation here proves that every material must fail. It does set the test for a new idea: show either a pair rate near 10⁻¹⁰ per second or a way to give nuclei keV energies without losing them to electrons.

## How the numbers were obtained

[`cf.energy.gap`](../src/cf/energy/gap.py) computes every entry. The cross sections come from [`cf.energy.fuels`](../src/cf/energy/fuels.py), which uses the [Bosch–Hale fits](beam.md#nuclear-reactions).

### One collision

For cross section $\sigma$ and wave number $k$ in the centre of mass, define $P=\sigma k^2/\pi$. This is often read as the reaction probability of a perfectly aimed pair. It is a sum over partial waves and an average over spins, so it needs care before it can serve as a limit. Splitting the reaction by total angular momentum $J$ gives

$$
P=(1+\delta)\sum_J\frac{2J+1}{N}\,\mathrm{Tr}\,A_J .
$$

Here $N$ is the number of spin states, 6 for D–T and 9 for D–D. $\delta$ is 1 for identical nuclei and 0 otherwise. Each $A_J$ gives the reaction probability for incoming waves of that $J$, so its eigenvalues lie between 0 and 1.

- **Random spins.** Averaging over spin leaves a probability that depends only on orbital angular momentum. No beam shape can exceed the largest of these terms, and together they add up to $P$ for D–T and $P/2$ for D–D. These are upper limits for any aim.
- **Chosen spins.** One spin state can beat the average. An eigenvalue of $A_J$ is at most its trace, so the probability is at most $3P$ for D–T and $4.5P$ for D–D, and never more than 1.

The gain limit is the energy released times this probability, divided by the collision energy.

| Pair | Spins | Largest gain | Collision energy at that point | Limit first reaches 1 at |
| --- | --- | ---: | ---: | ---: |
| D–T | random | 164 | 65 keV | 10.3 keV |
| D–T | chosen | 374 | 47 keV | 8.2 keV |
| D–D | random | 0.54 | 1,290 keV | never |
| D–D | chosen | 4.7 | 780 keV | 59 keV |

These are limits, and real pairs may fall well short of them, above all for D–D, where many partial waves contribute. They take the measured cross sections as exact and assume free nuclei that lose their full collision energy when they miss. D–D counts 3.65 MeV per fusion. Burning every tritium and helium-3 nucleus it makes would multiply that by 5.9.

### Cold targets

A deuteron slows down in pure, cold deuterium or tritium. The yield is the integral of cross section over stopping power, and the gain is that yield times the energy released, divided by the beam energy.

Stopping uses the Andersen–Ziegler form with the hydrogen coefficients of ICRU Report 49, as [implemented in Geant4](https://github.com/Geant4/geant4/blob/geant4-10.7-release/source/processes/electromagnetic/lowenergy/src/G4hICRU49p.cc). It agrees with the [NIST PSTAR table](https://physics.nist.gov/PhysRefData/Star/Text/PSTAR-t.html) for hydrogen within 2% from 1 keV to 5 MeV per proton. For 1 MeV protons it gives 683 MeV cm²/g against 676 from NIST.

These are estimates. They leave out energy lost to nuclear recoil, which would lower the gain slightly, and collisions below 0.5 keV. The D–T gain peaks at 190 keV. The D–D gain is 5.1 × 10⁻⁴ at 3.5 MeV and still rising at 9.8 MeV, where the fitted cross section ends.

### Heavier electrons

If electrons were $m$ times heavier, the energy curve of D₂ would keep its shape with distances divided by $m$ and energies multiplied by $m$. The deuterons keep their mass. We solve that curve with the same [radial solver](molecule.md) as before.

| Electron mass | Mean separation (Å) | Fusions per second |
| ---: | ---: | ---: |
| 1 | 0.76 | 2.0 × 10⁻⁶⁴ |
| 4.2 | 0.186 | 7.2 × 10⁻²⁴, twice the measured neutron limit |
| 9.2 | 0.086 | 5.8 × 10⁻¹¹, gives 1 W/cm³ |

The rates match [Table 2 of Koonin and Nauenberg (1989)](https://www.newenergytimes.com/v2/library/1989/1989KooninNauenberg.shtml) within a factor of 1.6 for masses of 1, 2, 5 and 10. The power assumes 2.9 × 10²² pairs per cm³, the PdD density with each deuteron in one pair.

### Drive sweep

The sweep uses the contact form of the reaction rate on the 6³ mesh at 300 K, so its gains differ slightly from the six-channel results above. Coupling is the peak force in the units of the [dynamics model](dynamics.md), which stops at 0.25. The standard pulse uses 0.04 and three cycles.

| Path | Coupling | Cycles per pulse | Levels | Work per pair (eV) | Gain |
| --- | ---: | ---: | ---: | ---: | ---: |
| PdD, +2% | 0.0004 | 3 | 40 | 8.4 × 10⁻⁸ | 4.7 × 10⁻⁹⁶ |
| PdD, +2% | 0.004 | 3 | 40 | 8.4 × 10⁻⁶ | 4.7 × 10⁻⁹⁸ |
| PdD, +2% | 0.04 | 3 | 40 | 8.3 × 10⁻⁴ | 5.0 × 10⁻¹⁰⁰ |
| PdD, +2% | 0.25 | 20 | 40 | 0.11 | 1.3 × 10⁻⁹⁹ |
| TiD₁.₅, +2% | 0.04 | 3 | 40 | 0.011 | 2.5 × 10⁻¹⁰⁰ |
| TiD₁.₅, +2% | 0.25 | 3 | 40 | 0.40 | 3.0 × 10⁻⁸⁷ |
| TiD₁.₅, +2% | 0.25 | 20 | 40 | 2.6 | 3.6 × 10⁻⁷⁴ |
| TiD₁.₅, +2% | 0.25 | 20 | 64 | 2.7 | 2.8 × 10⁻⁷⁰ |
| TiD₁.₅, +2% | 0.25 | 20 | 128 | 2.7 | 2.0 × 10⁻⁶⁹ |
| TiD₁.₅, +2% | 0.25 | 40 | 128 | 4.5 | 2.1 × 10⁻⁶⁷ |

Forty levels are too few for the long, hard pulses. With 128 levels the 20-cycle result has settled. A separate run with 160 levels and a finer time step agreed within 1%. In the 40-cycle run the top eighth of the levels still carries up to 2% of the rate. The sweep covers two crystals and is not a search for the best possible drive.

### Reference points

- **Palladium beam.** The gain comes from the [beam audit](beam.md).
- **Muons.** The gain is [150 fusions per muon](https://www.osti.gov/biblio/5934980), with uncertainties of 4 statistical and 20 systematic, times 17.59 MeV, divided by [about 5 GeV to make a muon](https://www.osti.gov/biblio/105359).
- **National Ignition Facility.** The laboratory [reports 8.6 MJ of fusion energy from 2.08 MJ of laser light](https://annual.llnl.gov/sites/annual/files/2026-02/llnlannual25-3-national-ignition-facility.pdf).

## Reproduce it

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.energy.gap --out results/breakeven --jobs 2
python -m pytest -q tests/test_energy_gap.py
```

The drive sweep takes most of the time, about 45 seconds of processor time.
