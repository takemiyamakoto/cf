# High-precision check of the crystal readout

The [audit](../src/cf/precise_replay.py) starts from the primary 40 fm nuclear response and the [cached crystal trajectories](extended_replay.md). It independently reconstructs the two spin sectors, six outgoing amplitudes, two branch totals, thermal rates, coherent event counts and gross energy gains in 50 decimal digits with 16 guard digits. It covers 45 direct paths, 1,800 vibrational levels, 90 equilibrium settings and 180 drives, including all ten structures.

## Input precision

The nuclear coefficients, thresholds, physical constants, electronic potential at the surface, vibrational spectrum, exterior transfer logs, integrated density matrices and drive work are binary64 inputs. The audit promotes the individual input values before subsequent arithmetic. The energy propagation of the crystal, time stepping of the density and computation of work are shared with the original replay. This is a precision comparison for those fixed inputs. The numerical differences do not bound errors in the Hamiltonian, electronic structure or preparation of the experiment.

## Nuclear matching

For each spin, evaluate the stored energy polynomial by Horner's rule, invert the small Green matrix, impose outgoing Coulomb logarithmic derivatives and solve the complex coupled system with the [multiprecision transport routines](../src/cf/surface_transport.py). This yields the entrance slope $L$, losses $\beta_c$ and complex outgoing amplitudes $v_c$ for a unit incident surface value. The Coulomb calculation uses a continued fraction in place of the ordinary replay's ODE integration. Both methods use the archived thresholds.

To reuse this smooth response across all local energies, the audit uses barycentric interpolation at 24 Chebyshev roots spanning 0 to 100 eV. It compares each complex amplitude, each partial flux and the entrance slope against direct high-precision solves at 0, 9, 23, 40, 50, 59, 78, 94 and 100 eV. If any relative difference is at least $10^{-50}$, it retries with 36 nodes. Failure of the second check stops the audit. This sampled check does not exclude structure between the test energies. Current conservation is checked again at each vibrational energy.

The local energy is the cached vibrational energy minus the finite part of the electronic potential at the 40 fm surface. The scale $m$ converts the slope and loss from the model mass to the exterior reduced mass as in [nuclear matching](../src/cf/nuclear.py). Write $\ell_u,\ell_P,\ell_Q$ for the three cached transfer logs and $v_*=\hbar/(\mu\,\mathrm{Å}\,\mathrm{fm})$ for the flux conversion. For channel $c$ in spin sector $J$ and level $i$, the complex readout is

$$
A_{ci} =
\sqrt{\frac{(2J+1)v_*m\beta_{ci}}{9}}\,
\frac{\exp(\ell_{u,i}-\ell_{Q,i})}{\exp(\ell_{P,i}-\ell_{Q,i})+m L_i}\,
\frac{v_{ci}}{|v_{ci}|}.
$$

This computes the phase directly through complex division. The phase and rate columns of `levels.csv` serve only as comparisons.

## Event and energy sums

For each stored time-integrated density $D$, compute every complex term of

$$
P_c=\sum_i A_{ci}\sum_j D_{ij} A_{cj}^* .
$$

The calculation retains all 1,600 density entries per product channel and checks the imaginary part of the result. It also computes a diagonal-only control. At temperature $T$ use normalized weights proportional to $\exp[-(E_i-E_0)/(k_B T)]$ and sum the six partial rates separately. Distinguishable channels contribute incoherently to the two product branches. Multiply the proton and neutron totals by their own model releases, then sum the energies. The driven gross gain divides that output by the positive drive work. A separate comparison checks the undriven background over the pulse duration.

## Reading the audit

- `mode=driven` gives expected events per pair in `proton`, `neutron` and `total`, expected eV per pair in `output` and dimensionless `gain`.
- `mode=thermal` gives rates per pair per second in the three count columns and eV per pair per second in `output`. It has no work denominator.
- `check_relative` is the largest relative discrepancy at the independent interpolation checks. `max_phase_error_rad` is the largest wrapped phase difference with the ordinary replay. `max_imaginary_fraction` gives the maximum absolute imaginary-to-real ratio in the driven counts.
- The remaining `*_relative` fields compare with `levels.csv`, `thermal.csv` or `driven.csv`. For a reference stored as a decimal logarithm $z$, the comparison is $|x/10^z-1|$ using the high-precision result $x$. The per-level maxima span all 40 levels of that path. `max_partial_relative` covers the six channels, `max_branch_relative` covers the two branches and `max_spin_gain_relative` covers the two spin sectors.

The reported high-precision digits make repeated calculations comparable. The precision of the underlying physical rates is much lower and must be assessed separately with the basis and radius scans.

## Reproduction

Use the same cache produced by the [ordinary replay](extended_replay.md). The audit verifies the cache fingerprint, input spectrum, exterior transfer and work fields. Missing or stale trajectories must be regenerated by the ordinary replay. The following command writes `precision_audit.csv` inside the chosen source directory. Pass `--out path/to/audit.csv` to place it elsewhere.

```sh
python -m cf.precise_replay --source run/paired/expanded \
    --cache run/paired/exteriors --jobs 6
python -m pytest -q tests/test_precise_replay.py
```

The [tests](../tests/test_precise_replay.py) include phase-sensitive destructive interference, thermal and branch sums, and direct multiprecision scattering checks at an additional energy in both spin sectors.
