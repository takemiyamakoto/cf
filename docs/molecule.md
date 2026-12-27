# Isolated D₂ as a check on nuclear contact

Can the radial solver recover a published prediction for an extremely small
fusion rate? For one free D₂ molecule in its vibrational and rotational ground
state, it gives **4.0 × 10⁻⁶⁴ s⁻¹** using the radius and rounded rate constant
of [Koonin & Nauenberg (1989)](https://doi.org/10.1038/339690a0).
Their theoretical estimate is **3 × 10⁻⁶⁴ s⁻¹**. This tests the solver and
unit conversions on a separate potential. It provides no experimental
validation of fusion in metals or of the screened lattice potential.

Run from an installed checkout with

```sh
python -c 'from cf.molecule import benchmark; import json; print(json.dumps(benchmark(), indent=2))'
```

## Electronic potential

We take the analytic Born–Oppenheimer singlet H₂ potential from
[Olivares-Pilón & Turbiner, section IV](https://arxiv.org/pdf/1705.03608#page=25),
using the same nuclear charges as H₂ but the reduced mass of two deuterons
for nuclear motion. With distance R in bohr, the potential in rydbergs
is the mean of the singlet and triplet curves minus half their splitting.
The implementation evaluates rational functions from Eqs. 57–58 and 67–70
directly, without importing tables or tuning a parameter against the rate.

Two details matter when reading the preprint.

* Equation 57 requires the coefficient of R⁸ in the numerator. We use
  3.612628, labeled b₈ in Eq. 58. The denominator has no such term.
* Each separated atom contributes −1 Ry. Consistent with Eqs. 59 and 63,
  we use the average of the two helium energies plus 2 Ry for the mean
  offset in Eq. 64. The printed Eq. 66 has an inconsistent energy origin.
  This choice reproduces the fit at one bohr to within 2 × 10⁻⁶ Ry and
  yields the united-atom limit below.

As the nuclei approach, the two electrons see a helium nucleus. The repulsive
nuclear term remains singular. In units of Ry the singlet curve therefore tends
to 2/R − 3.807448754 + O(R²), including the electronic binding offset.
At long range it tends to −12.99805341/R⁶. The fitted minimum is −4.748 eV
near 0.7415 Å. The [radial solver](pair.md) obtains −4.556 eV including
zero-point motion. Its 0.74 Å and 0.38 eV scale arguments only set up the
numerical mesh. The molecular potential replaces the entire lattice model.

## Point contact and the historical convention

The [1989 preprint](https://www.newenergytimes.com/v2/library/1989/1989KooninNauenberg.shtml)
specifies a sampling radius ρ = 0.0002 bohr (10.58 fm) and quotes a
rounded rate coefficient of 1.5 × 10⁻¹⁶ cm³/s for the two D–D channels.
We normalize the radial function by ∫u² dr = 1. The density at ρ is
|u(ρ)/ρ|²/(4π), with point limit |u′(0)|²/(4π). The regular Coulomb
solution on the logarithmic grid gives the ratio of these densities,
even though ρ lies inside the first uniform mesh interval.

| Calculation | Rate per molecule (s⁻¹) |
|---|---:|
| Point contact with the standard simulator coefficient | 2.04 × 10⁻⁶⁴ |
| At ρ with the same coefficient | 4.09 × 10⁻⁶⁴ |
| At ρ with the rounded 1989 coefficient | 3.99 × 10⁻⁶⁴ |
| Published estimate | 3 × 10⁻⁶⁴ |

The radius convention accounts for a factor of about two. The remaining
factor of 1.33 relative to the rounded published estimate corresponds to
0.12 in log₁₀ rate. Koonin and Nauenberg used the Kołos–Wolniewicz
potential and a different short-range extrapolation. Small differences
under the barrier accumulate exponentially, and the reference has only one
significant figure. The benchmark cannot separate those contributions.
Refining the mesh from 0.001 to 0.0005 Å changes the calculated log₁₀ rate
by less than 10⁻⁶. That numerical check says nothing about errors from the
electronic fit, nonadiabatic corrections or the nuclear contact approximation.
