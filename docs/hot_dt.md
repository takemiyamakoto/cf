# Gain with hot electrons, once they are paid for

[`cf.energy.hot`](../src/cf/energy/hot.py) asks one question. A deuteron beam in
tritium can return more fusion energy than it carries if the electrons are hot.
**Does that survive when the heat that keeps the electrons hot is counted as input?**

**Yes in a clean, well confined plasma. No in a crystal's mixture of metal and fuel.**
With one confinement time for all stored energy, gain 1 needs an electron density
times confinement time of at least **1.6 × 10¹⁹ s/m³**. The beam then lowers the
requirement by only 10% compared with the best plasma heated without a beam. In a
fully ionized TiD₂, ZrD₂ or PdD mixture, **no confinement time is long enough**.

This is a power balance for a generic steady plasma. It is not a machine design and
does not say how to reach the confinement.

```bash
python -m cf.energy.hot --out results/hot_dt
```

## What counts as gain

Gain is fusion power divided by external heating power absorbed by the plasma. Heating
is the beam plus any auxiliary heating. All fusion energy counts, including the 80%
carried by neutrons. Alpha heating is internal and never counts as input.

This gain leaves out the wall-plug efficiency of the beam, magnets, cooling, pumping,
tritium handling and conversion to electricity. The [electricity section](#electricity)
adds the first and last of these.

## The model

One uniform plasma has electrons at $T_e$ and thermal ions at $T_i$. Dividing every
power by $n_e^2$ leaves only the product $n_e\tau_E$, so no density has to be chosen.

**Charge neutrality.** $n_e = n_D + n_T + n_b + \sum_z q_z n_z$. Beam ions $n_b$ and
impurities both displace fuel.

**Beam and alpha slowing.** Each ion loses energy to every species at the mean rate for
a Maxwellian background,

$$
\frac{dE}{dt}=-2E\sum_s\nu_s\left[\frac{m}{m_s}\psi(x_s)-\psi'(x_s)\right],\qquad
\nu_s=\frac{Z^2Z_s^2e^4 n_s\ln\Lambda}{4\pi\epsilon_0^2m^2v^3},\qquad
x_s=\frac{m_sv^2}{2T_s},
$$

with $\psi(x)=\frac{2}{\sqrt\pi}\int_0^x\sqrt t\,e^{-t}dt$. For fast electrons this
becomes the familiar $2E/\tau_s$. At $2\max(T_e,T_i)$ the ion joins the thermal
population and leaves its remaining energy there.

**Fusion.** Thermal and beam reactions use the cross section in
[`cf.energy.fuels`](../src/cf/energy/fuels.py). The beam rate averages over the thermal
motion of the tritons. D–D reactions and reactions between two beam ions are left out.

**Losses.** Transport removes $\frac32(n_eT_e+\sum n_iT_i)/\tau_E$. The same $\tau_E$
applies to electrons and ions. Bremsstrahlung includes the relativistic and
electron–electron terms tabulated in [Xie, Fig. 1](https://arxiv.org/abs/2404.11540).

**Balance.** Electrons and ions each have a power balance, linked by Coulomb collisions.
Auxiliary heating of either may be any amount that is not negative. A constrained search
finds the state with the least $n_e\tau_E$ for a given gain.

**Fuel left by the beam.** Slowed beam deuterium stays for one $\tau_E$ and dilutes the
tritium. The search may add deuterium but cannot remove this amount.

## Confinement needed for gain 1

We compare two kinds of beam. In the first, fast ions leave at the same rate as thermal
energy, so **one confinement time covers all stored energy**. This matches how
experiments usually define it. In the second, fast ions are never lost before they slow down.

Least $n_e\tau_E$ for gain 1, in 10¹⁹ s/m³, at Coulomb logarithm 17.

| $T_e$ (keV) | Thermal, $T_i=T_e$ | Thermal, $T_i$ free | Beam, one confinement time | Beam, fast ions never lost |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 225 | 203 | 78.9 | 78.0 |
| 4 | 48.5 | 42.8 | 10.1 | 3.53 |
| 5 | 23.2 | 18.3 | 2.54 | 0.34 |
| 6 | 14.2 | 9.05 | 1.83 | 0.31 |
| 7 | 9.90 | 4.48 | 1.64 | 0.33 |
| 8 | 7.50 | 2.56 | 1.59 | 0.37 |
| 10 | 5.07 | 1.79 | 1.59 | 0.43 |
| 12 | 3.94 | 1.78 | 1.62 | 0.50 |
| 15 | 3.12 | 1.90 | 1.74 | 0.61 |
| 20 | 2.62 | 2.09 | 1.92 | 0.79 |
| 30 | 2.55 | 2.48 | 2.29 | 1.23 |
| **Minimum** | **2.51** at 25.7 keV | **1.75** at 11.0 keV | **1.58** at 10.5 keV | **0.31** at 5.8 keV |

The beam helps most below 8 keV. At 5 keV it cuts the requirement by a factor of 7
compared with a thermal plasma whose ions may be hotter. Near the minimum the
advantage is 10%, because hot thermal ions then react well without it.

The last column falls to 0.31, but that number is easy to misread. Its fast ions stay
**7.8 times longer** than the thermal energy and hold 2.9 times as much energy. A plasma
that loses its fast ions as quickly as its heat cannot reach it. A
[1976 Princeton study](https://www.osti.gov/servlets/purl/7140892) of two opposed beams
notes the same condition. It found gain 1 at 0.2 for ideal conditions and 0.8 with
realistic losses, in the same units.

In terms of density, temperature and time, a thermal plasma with $T_i=T_e$ needs
4.65 × 10²⁰ keV s/m³ at 13.7 keV. The beam with one confinement time needs
1.1 × 10²⁰ at 7 keV, counting thermal energy only. Fast ions add another 48% to the
stored energy there.

### Electrons at fixed temperature

If hot electrons cost nothing, the best beam gain passes 1 at $T_e$ = 3.77 keV and
reaches 2.32 at 10 keV with ions at the same temperature. Textbook drag on cold tritium
gives a similar 3.95 keV and 2.26. Paying for the heat removes the sharp threshold.
Instead, the confinement needed climbs steeply below about 4.5 keV.

### Coulomb logarithm

| $\ln\Lambda$ | Free-electron threshold (keV) | Beam, one confinement time | Beam, fast ions never lost | Thermal, $T_i$ free |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 2.40 | 1.11 | 0.18 | 1.69 |
| 13 | 2.97 | 1.34 | 0.23 | 1.72 |
| 15 | 3.37 | 1.48 | 0.27 | 1.73 |
| 17 | 3.77 | 1.58 | 0.31 | 1.75 |
| 20 | 4.39 | 1.62 | 0.38 | 1.77 |

The last three columns are least $n_e\tau_E$ in 10¹⁹ s/m³. Weaker drag helps the
beam. Over the range from 15 to 20, which covers uncertainty near the usual value of 17,
the first beam column changes by 10%. Two optima compete there. In one, electrons and ions
have similar temperatures near 7 to 9 keV. In the other, ions are much hotter than
electrons. At 17 they agree within 0.1%, so the best temperature is not sharply defined.

### Other assumptions

Least $n_e\tau_E$ for gain 1 with a beam, in 10¹⁹ s/m³.

| Change from the one-confinement-time case | Result |
| --- | ---: |
| None | 1.58 |
| Fast ions confined for 3 τ_E | 0.79 |
| Fast ions confined for 10 τ_E | 0.46 |
| No fast-ion loss, fast energy at most half of thermal | 0.92 |
| Slowed beam deuterium removed at once | 1.09 |
| Slowed beam deuterium kept for 3 τ_E | 1.70 |
| Equal electron and ion temperatures | 1.60 |
| Ion Coulomb logarithm 22 | 1.60 |
| No alpha heating | 1.84 |
| Twice the radiation | 1.58 |
| Helium at 2% of the electron density | 1.70 |

**Fast-ion confinement matters most.** Alpha heating, radiation and the ion Coulomb
logarithm change little at gain 1. Helium ash builds up to about 0.3% of the electron
density for each unit of helium residence time over $\tau_E$.

## Metal from the crystals

Metal hurts twice. Its electrons displace fuel, and its ions radiate. We take the
crystal's hydrogen as an equal D–T mixture, which is much better fuel than the deuterium
in our crystals.

Largest number of metal atoms per hydrogen nucleus that allows gain 1, **with unlimited
confinement**:

| Metal | Bremsstrahlung only | With line radiation | Full crystal | Crystal over limit |
| --- | ---: | ---: | ---: | ---: |
| Titanium | 0.14 to 0.35 | 0.088 to 0.11 | 0.5 (TiD₂) | 4.5 to 5.7 times |
| Zirconium | 0.057 to 0.089 | 0.03 to 0.033 | 0.5 (ZrD₂) | 15 to 17 times |
| Palladium | 0.046 to 0.068 | 0.024 to 0.026 | 1 (PdD) | 39 to 42 times |

The range spans ions with ten electrons still bound to fully stripped ions. An
idealized beam, with no fast-ion loss and instant removal of slowed deuterium, raises
these limits by at most 4%.

At finite confinement the limits are lower. With line radiation and $n_e\tau_E$ of
3 × 10¹⁹ s/m³, a beam plasma tolerates 0.018 Ti, 0.008 Zr or 0.006 Pd per hydrogen.

### What the bremsstrahlung number bounds

For a given ion charge, bremsstrahlung at that charge is a **lower bound on radiation**.
The metal limit it gives is therefore an upper bound for that charge. It is not a
bound for all charges, because an ion that keeps electrons displaces less fuel. Ten bound
electrons, a full neon-like core, raises the titanium limit from 0.14 to 0.35. We treat
that as the generous end at the 15 to 30 keV electron temperatures where these limits occur.

Bremsstrahlung alone greatly understates the loss. At 10 keV, published total radiation is
4.4 times the fully stripped bremsstrahlung for Ti, 4.6 times for Zr and 6.0 times for Pd.

The total rates come from [Pütterich et al. (2019), Fig. 1](https://strathprints.strath.ac.uk/67473/).
We read the vector curves of the accepted manuscript. The same reading of the hydrogen
curve matches analytic bremsstrahlung within 2% from 10 to 100 keV. The paper has no
palladium curve, so we interpolate between molybdenum and silver. Its data assume an
ionization balance without transport, at 5 × 10¹⁹ electrons/m³.

**Every ion charge and radiation model we tested rules out the crystals.** The most favorable one,
titanium with ten bound electrons and no line radiation, reaches gain 0.47 with perfect
confinement. With line radiation TiD₂ reaches at most 0.06, ZrD₂ 0.007 and PdD 0.001.
Even free hot electrons do not rescue a beam in the mixture, because the metal's own
electrons slow it. At 10 keV its best gain is 0.16 in fully stripped TiD₂, 0.09 in ZrD₂ and
0.04 in PdD, before any radiation is counted. With ten bound electrons and electrons at
40 keV, TiD₂ reaches 0.57.

## Electricity

We assume 40% of all heat leaving the plasma becomes electricity and 40% of wall-plug
power reaches the plasma as heating. Neutrons deposit their birth energy and no more.

| Per unit of absorbed heating at gain 1 | |
| --- | ---: |
| Electricity in | 2.50 |
| Electricity out | 0.80 |
| Out over in | 0.32 |

**At gain 1 the system returns a third of the electricity it uses.** Break-even needs gain
5.25, before magnets, cooling and pumping. That raises the least $n_e\tau_E$ to
6.6 × 10¹⁹ s/m³ with a beam and 6.8 × 10¹⁹ without. The beam advantage is then 2%.

## Comparison with tokamaks

Measured values come from Tables 1 and 4 of
[Wurzel & Hsu (2025)](https://arxiv.org/html/2505.03834v6). We use the density and
temperature with subscript 0, which we take to be central values, and the listed
$\tau_E^*$. The model column is the least $n_e\tau_E$ for the **same gain and electron
temperature**, with one confinement time.

| Shot | Measured gain | Central $n_e\tau_E$ (s/m³) | Model least (s/m³) | Ratio |
| --- | ---: | ---: | ---: | ---: |
| TFTR 76778 | 0.28 | 1.62 × 10¹⁹ | 3.68 × 10¹⁸ | 4.4 |
| TFTR 80539 | 0.27 | 1.73 × 10¹⁹ | 3.77 × 10¹⁸ | 4.6 |
| JET 42976 | 0.63 | 2.09 × 10¹⁹ | 1.11 × 10¹⁹ | 1.9 |

These devices already had the central $n_e\tau_E$ that the model asks for at gain 1 and
reached 0.27 to 0.63. **The model is optimistic by a factor of about 2 to 5 when read
against central values.** It assumes a uniform plasma, no impurities and the best possible
fuel mix, ion temperature and beam. It also assumes a steady state, which we did not
verify for these shots.

## What could change the conclusion

* **Fast-ion confinement.** It moves the beam requirement by a factor of 5.
* **Profiles.** Real plasmas are cooler and thinner away from the center.
* **Losses we omit.** Synchrotron radiation, charge exchange, incomplete beam absorption
  and fast-ion instabilities all raise the requirement. So does helium ash.
* **Gains we omit.** Reactions between beam ions, or a second beam of tritons, would lower
  it. The 1976 study shows the size of that effect.
* **The beam as test particles.** We treat beam ions as slowing on thermal species even
  when they are 16% of the electron density. They are 36% in the ideal case, where this is a
  weak approximation.
* **Heating.** Auxiliary power is absorbed completely and can go to either species.

Better confinement cannot rescue the crystal mixture, because its limits already assume no
transport loss. We did not calculate reactions between beam ions or a tritium beam there.

## Checks

The [tests](../tests/test_energy_hot.py) compare the model with published values and
separate calculations.

| Check | Model | Reference |
| --- | ---: | ---: |
| Ideal ignition temperature | 4.33 keV | [4.3 keV](https://arxiv.org/abs/2105.10954) |
| Least $nT\tau$ for gain 1, $T_i=T_e$ | 4.65 × 10²⁰ keV s/m³ | [4.6 × 10²⁰](https://arxiv.org/abs/2105.10954) |
| Least $nT\tau$ for ignition | 2.95 × 10²¹ keV s/m³ | [2.9 × 10²¹](https://arxiv.org/abs/2105.10954) |
| Largest helium residence over $\tau_E$ | 15.4 | [15.2](https://strathprints.strath.ac.uk/67473/) |
| Same ratio with 4.6 × 10⁻⁴ xenon | 4.8 | [5](https://strathprints.strath.ac.uk/67473/) |

* The critical energy for equal drag on ions and electrons matches
  [14.8 $A_bT_e(Z_i^2/A_i)^{2/3}$](https://arxiv.org/html/2610.35072) within 3%. The
  electron drag time matches the [0.023 s scaling in an ITER lecture](https://www.iter.org/sites/default/files/media/2026-07/l-7_wang.pdf)
  within 6%.
* A Fokker–Planck solution with energy diffusion gives beam fusion yields within 5% in the
  four tested cases. A separate scan of 21 cases stayed within 10%.
* Averaging the test-ion drag over a Maxwellian reproduces the electron–ion exchange.
  Averaging the beam reactivity reproduces the thermal reactivity.
* Shares of beam energy sum to one and the total power balance closes to rounding.
* Random sampling finds no feasible state better than the search. Differential evolution
  also found none.
* A grid search confirms gain 1 at the titanium limit found by the constrained search.

The underlying cross-section fit and the separate published reactivity fit differ by up
to 0.8% for D–T. We claim no agreement tighter than 2%.

[Tables and figure](../results/hot_dt/README.md)
