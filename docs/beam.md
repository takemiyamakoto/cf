# Beam benchmark and energy audit

[`cf.beam`](../src/cf/beam.py) asks two separate questions about the 2025
Thunderbird experiment.

1. How much fusion power does the reported neutron signal imply?
2. How well does an idealized beam transport calculation predict that signal?

The detector calculation reproduces the published estimate. The transport
calculation **overpredicts the count rate by a factor of 65** in the nominal
case. This is a failed absolute-yield prediction. We report the discrepancy
and do not use the model to normalize the bound-pair simulation. All three
calculations have distinct physical inputs.

Run the audit after installing the package.

```python
import json
from cf.beam import benchmark

print(json.dumps(benchmark(), indent=2))
```

## Reconstructing the experiment

The data come from [Chen et al., Nature 644, 640–645 (2025)](https://doi.org/10.1038/s41586-025-09042-7)
and [Supplementary Notes 1, 7, 8, 10 and 11](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-025-09042-7/MediaObjects/41586_2025_9042_MOESM1_ESM.pdf#page=21).
The supplement's detector inputs allow a useful distinction between counts at
one detector, neutrons emitted in all directions, and all reactions.

| Quantity | Value | Basis |
| --- | ---: | --- |
| Detector count rate | 165 s⁻¹ | Note 11 example, already includes loading |
| Distance to front face | 0.12 m | Coaxial point-source approximation |
| Detector radius | 0.0635 m | Circular entrance |
| Intrinsic efficiency | 0.54 | Note 11 |
| Neutron branch fraction | 0.5 | Approximation in the measurement analysis |
| Mean primary energy | 3.65 MeV | Equal weighting of 3.27 and 4.03 MeV |
| Electrical beam input | 15 W | 30 kV times 0.5 mA |
| Electrochemical input during loading | 0.76 W | 3.8 V times 0.2 A |

For an isotropic source, the circular detector subtends solid angle
$\Omega=2\pi(1-d/\sqrt{d^2+r^2})$. Its acceptance is $a=0.54\Omega/(4\pi)$,
about 3.14% of emitted neutrons. With gross count rate $c$ and background $b$,
the inferred reaction rate is $2(c-b)/a$. Following Note 11, `benchmark()` uses
the quoted 165 s⁻¹ directly. A second field shows the sensitivity to subtracting
the reported 0.21 s⁻¹ background if that rate were gross.

| Derived quantity | This calculation |
| --- | ---: |
| Fusion rate | 10,525 s⁻¹ |
| Primary fusion power | 6.155 nW |
| Fusion power divided by beam power | 4.103 × 10⁻¹⁰ |
| Fusion power divided by beam and cell power | 3.906 × 10⁻¹⁰ |
| Rate required to cover 15 W | 2.565 × 10¹³ s⁻¹ |

Note 11 rounded the solid angles to 0.73 and 12.57 sr and used a rounded
electronvolt conversion, giving 10,523 s⁻¹ and 6.15 nW. We retain precision
through the calculation and use the SI elementary charge. Numerical digits
are shown for reproducibility. They do not imply detector accuracy.

These are **partial power balances**. The paper separately describes microwave
power to sustain the plasma. Neither ratio includes that source, startup,
vacuum pumping, cooling, supply inefficiencies or conversion to electricity.
Fusion power here is inferred nuclear energy per unit time. Beam heating is
excluded from the numerator.

### How much did loading change the rate?

Figure 3 and its accompanying text give three pairs of detector plateaux.
From the printed rates the fractional change is $c_{\rm after}/c_{\rm before}-1$.

| Campaign | Before (s⁻¹) | After (s⁻¹) | Recomputed change |
| --- | ---: | ---: | ---: |
| 1 | 135.5 | 156.7 | 15.65% |
| 2 | 142.9 | 159.2 | 11.41% |
| 3 | 138.6 | 164.3 | 18.54% |

The unweighted mean is 15.20% and its sample standard error is 2.07
percentage points across three campaigns. The first ratio in particular
differs slightly from the caption's 15.1%. The mean agrees with the paper's
15(2)% at its reported precision. The standard error describes scatter across
these three pairs. It omits systematic errors in efficiency, geometry,
anisotropy, background and the assumption of equal branching.

The mean increase is 21.07 detected counts per second, equivalent under the
same assumptions to 0.786 nW more fusion power. Dividing that increase by
0.76 W gives an incremental ratio near 10⁻⁹ during loading. This comparison
uses steady plateaux only. A full-cycle analysis would need synchronized
power and count histories, including the period when the enhancement
persisted with the cell switched off. A positive change in the ratio of
output to input does not imply that output exceeds input.

## Independent transport check

The model uses the reported voltage and current, one pure-Pd range constraint
and a bulk loading assumption. The detector count never enters this calculation.

### Nuclear reactions

The two bare cross sections follow [Bosch & Hale, Nuclear Fusion 32 (1992),
Table IV](https://doi.org/10.1088/0029-5515/32/4/I07), checked against the
[MIT MFE Formulary, sections 9.5 and 9.7](https://library.psfc.mit.edu/catalog/online_pubs/MFE_formulary_2014.pdf#page=80).
For these D–D channels, the fit is a fourth-degree polynomial $S_j$
times the Coulomb penetration factor divided by energy,

$$
\sigma_j(E) = 10^{-31}\frac{S_j(E)}{E}\exp(-31.3970/\sqrt E)\ \mathrm{m^2}.
$$

The argument is centre-of-mass energy in keV, half the lab energy for equal
masses with a stationary target. The code restricts both fits to their common
domain of 0.5–4900 keV. The yield integral stops at 1 keV lab energy. It omits
the unsupported low-energy contribution and any additional solid-state
screening or coherence. Never transfer this fit to thermal crystal energies.

### Energy loss and path length

The magnitude of energy loss per unit length is modeled in eV/nm with lab
energy $E$ in keV.

$$
L(E)=k\sqrt E+10^{-9}\sum_i n_i s_{n,i}(E)
$$

* The nuclear stopping term describes **elastic recoil**, distinct from
  fusion. We use the universal Ziegler–Biersack–Littmark fit as tabulated in
  [Prochazka, CATIMA Physics Manual, equations 2–6](https://isotopea.com/webatima/v15/catima.pdf#page=2).
  Target densities $n_i$ are in m⁻³ and the cross sections $s_{n,i}$ in
  eV m². The quadrature splits at the D-on-D fit's change of branch.
* The velocity-proportional electronic term is motivated by [measurements
  in Pd below 10 keV](https://doi.org/10.1103/PhysRevA.88.012903). Extending
  this shape to 30 keV and retaining its coefficient in loaded Pd are
  approximations. We determine $k$ by matching the integral of reciprocal
  stopping in pure Pd to 180 nm at 30 keV. The pure Pd density is 12.007
  g/cm³ and molar mass 106.42 g/mol, as in Note 10.
* The paper's 180 nm is a **projected** range in a TRIM simulation with
  63.5 nm straggle. Treating it as a straight path is a simplifying assumption.
  That straggle measures the spread of individual ion depths and is no error
  bar on the mean. See [NIST's distinction between projected and continuous
  slowing-down ranges](https://pml.nist.gov/PhysRefData/Star/Text/programs.html).
* We approximate the loaded Pd host density by four Pd sites per 68.12 Å³
  from the fully loaded 77 K cell in Note 1. Scaling by 0.7 D per Pd gives
  $4.11\times10^{28}$ D/m³. This is an illustrative bulk density. The paper
  measured the loading ratio on separate samples, leaving the near-surface
  concentration during bombardment uncertain.

The rare-reaction approximation gives the channel rate in events per second,

$$
R_j = \frac{m I}{e} n_D\int_1^{30/m}
 \frac{10^{-6}\sigma_j(E/2)}{L(E)}\,dE,
$$

where $m$ is the number of deuterons sharing one elementary charge and the
factor $10^{-6}$ converts keV divided by eV/nm to metres. The total probability
per incident deuteron is much less than one, so losses of incident ions by
fusion are negligible. We use adaptive quadrature and check both channels
against independent uniform-grid integration in the tests.

### Sensitivity and limits

For the nominal D⁺ assumption, the loaded target gives a modeled range
of 177 nm and 2.23% of the kinetic energy lost to elastic recoil. The remaining
loss goes to the effective electronic term in this model. The prediction of
about 10,742 counts/s against an observed 165 counts/s shows that **matching
the range alone does not validate the reaction rate**.

To expose one source of uncertainty, the following hypothetical cases
conserve beam power and split a molecular ion's energy equally on dissociation.
[Independent plasma measurements](https://pure.mpg.de/rest/items/item_2139545_1/component/file_2139544/content?download=true)
demonstrate that a deuterium source can contain multiple ion species. These
cases do not assert a composition for Thunderbird.

| Assumed charge carrier | Modeled fusion power / beam power |
| --- | ---: |
| D⁺ | 2.68 × 10⁻⁸ |
| D₂⁺ | 1.81 × 10⁻⁹ |
| D₃⁺ | 2.03 × 10⁻¹⁰ |

They are sensitivity scenarios, not confidence limits. The same measured
power can correspond to very different collision energies. The missing
inputs include the actual species and energy distributions, fraction of
the current carried by incident ions, angular distribution, reflection,
straggling, stopping in the loaded material and deuterium depth profile.
One observed count rate cannot identify them independently. The comparison
provides no evidence for an interference effect.
