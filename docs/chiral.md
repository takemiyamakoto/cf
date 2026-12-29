# An independent nuclear benchmark from chiral effective field theory

The [benchmark](../src/cf/chiral.py) uses published predictions for the two main D–D reaction channels. Its purpose is to test the nuclear normalization independently of the historical 110 keV b value in the [pair model](pair.md). The four-nucleon calculation belongs to Viviani and colleagues. This repository converts their predictions into the units and normalization of the crystal calculation. **This comparison retains the local rate approximation.**

## What was calculated in the literature

[Viviani et al., Physical Review Letters 130, 122501 (2023)](https://doi.org/10.1103/PhysRevLett.130.122501) solved coupled four-nucleon scattering using hyperspherical harmonics. The entrance and exit channels are D + D, proton + triton, and neutron + helium-3. They used chiral two-nucleon interactions at N³LO and three-nucleon interactions at N²LO. Three-body couplings were constrained by three-nucleon binding energies and tritium beta decay. D–D fusion measurements provided a comparison.

The numerical inputs below come from section 3 of the authors’ [2023 proceedings, page 3](https://inspirehep.net/files/fc3a3fe08ab5d1beaa365ec51e2c7565#page=3), [doi:10.1088/1742-6596/2586/1/012076](https://doi.org/10.1088/1742-6596/2586/1/012076). The [preprint, sections III–IV](https://arxiv.org/pdf/2207.01433#page=2) gives the cross-section convention and the same threshold estimates.

| Exit channel | Unpolarized $S(0)$ in keV b | Central $A$ in Å³/s |
| --- | ---: | ---: |
| Proton + triton | 50.8 ± 1.9 | 7.084 × 10⁷ |
| Neutron + helium-3 | 51.0 ± 1.4 | 7.112 × 10⁷ |

The authors varied their regulator cutoff between 500 and 600 MeV to estimate sensitivity. This probes part of the uncertainty in the nuclear Hamiltonian. It supplies neither a probability distribution nor a full error budget. The code shifts both channels to their lower or upper values together to test extremes. The labels do not identify which cutoff produced each endpoint.

## Matching the normalization

For relative speed $v$, reduced mass $\mu=m_d/2$, center-of-mass energy $E=\mu v^2/2$ and $x=2\pi\alpha c/v$, the cross section in branch $b$ is $\sigma_b(E)=S_b(E)e^{-x}/E$. Divide $\sigma_b v$ by the dimensionless density enhancement or suppression of a regular Coulomb scattering state at the origin, $x/(e^x-1)$, before taking the low-speed limit.

$$
A_b = \lim_{v\to 0}\frac{\sigma_b(E)v}{x/(e^x-1)}
    = \lim_{v\to 0}\frac{S_b(E)(1-e^{-x})}{\pi\alpha\mu c}
    = \frac{S_b(0)}{\pi\alpha\mu c}.
$$

The conversion uses $1\ \mathrm{keV\,b}=10^3\ \mathrm{eV}\times10^{-28}\ \mathrm{m^2}$. In a crystal with relative pair density $P(0)$ in Å⁻³ the conditional rate is $A_bP(0)$ in s⁻¹. The crystal wave function already contains barrier penetration. Applying another Gamow factor would count it twice. The two final states are distinct, so their rates add. To obtain the energy return, weight the expected counts in each channel by that channel’s released energy before adding.

| Case | Summed $S(0)$ in keV b | Summed $A$ in Å³/s | Event count relative to the historical model at fixed density |
| --- | ---: | ---: | ---: |
| Lower | 98.5 | 1.3735 × 10⁸ | 0.89545 |
| Central | 101.8 | 1.4195 × 10⁸ | 0.92545 |
| Upper | 105.1 | 1.4655 × 10⁸ | 0.95545 |

These ratios refer to counts at the same pair density and exposure. They are independent of the crystal by construction. Using free-space nuclear predictions assumes that the crystal changes the approach wave function while leaving the short-range strong interaction unchanged. The paper’s totals include several partial waves. Applying the unpolarized threshold totals to a single radial crystal coordinate cannot resolve those amplitudes, spin preparation, a finite interaction radius, or phases between final states.

## Reproduce the conversion

From the repository root after [installation](../README.md#run-it), run

```sh
python -c 'from cf.chiral import coefficients; print(coefficients())'
python -m pytest -q tests/test_chiral.py
```

The pair returned by `coefficients()` is ordered proton first, neutron second. Pass `"lower"` or `"upper"` for the sensitivity cases. The tests check the channel order, unit conversion, the historical normalization ratio and the direct finite-speed expression at 100 eV with the input $S$ held fixed.
