# Basis stability of undriven D–D rates

The [thermal calculation](../src/cf/thermal_stability.py) reuses only the exterior crystal data from each direct electronic path. Every nuclear case supplies fresh amplitudes for each of the 40 vibrational levels. The input temperatures are 100 and 300 K. These rates describe one unpolarized pair in equilibrium. No drive work enters, so there is no energy gain ratio for this calculation.

## Calculation

The level archive gives the vibrational energy $e_i$, the local nuclear energy in eV and the three natural logarithms used in [radial transport](exterior.md). Both spin sectors must share the same transfer data. Every nuclear solution must have its surface at 40 fm. A change of radius would require a new exterior calculation.

At each local energy the solver evaluates the two coupled nuclear responses and applies [the amplitude matching calculation](../src/cf/nuclear.py). The archived primary losses and reaction phases are excluded from the matching inputs. The resulting rate in product channel $c$ is

$$
R_c(T)=\sum_i
\frac{\exp[-(e_i-e_0)/(k_B T)]}{\sum_j\exp[-(e_j-e_0)/(k_B T)]}
(2J_c+1)|A_{ci}|^2 .
$$

The amplitude $A_{ci}$ already carries the square root of the spin weight $1/9$. The remaining factor is 1 for the spin-zero entrance and 5 for the spin-two entrance. Rates for orthogonal final states add. Each proton or neutron branch includes one outgoing S wave and two D waves. Summing both branches gives the total event rate.

The primary calculation must reproduce all six partial rates, both branches and their total in `thermal.csv` within $10^{-9}$ in base-ten logarithms before any tables are written. This verifies the replay and its normalization given the same inputs.

## Reading the tables

- `thermal_variations.csv` gives base-ten logarithms of all nine rates in s⁻¹ for every direct path, temperature and nuclear case. The channel labels follow [the coupled replay](coupled_replay.md).
- `thermal_steps.csv` follows the order in `scattering/sequence.csv`. For each pair of successive sizes, each field `max_*_change_pct` is the largest $100|R_{\rm new}/R_{\rm old}-1|$ across both temperatures and every direct path of that material, including the coarser electronic grids. `max_change_pct` is the maximum across all nine quantities.
- `status` is `insufficient` for the first two increases. Each later row evaluates the three most recent increases. `stable` requires every change to be below 1%, with ties at numerical precision counted as failures. The column `window_max_change_pct` gives the largest change in that window. The final row of each series and crystal reports the test at the largest basis.

Stability on one sequence checks only the selected basis direction and fixed inputs. It cannot establish convergence of the entire nuclear solution, validate the interaction, or bound errors in electronic screening.

## Reproduction

After the [crystal replay](coupled_replay.md) has written `levels.csv` and `thermal.csv`, run from an installed checkout. The two model families use separate archives.

```sh
python -m cf.thermal_stability --source results/resolved/nested --out run/resolved/nested
python -m cf.thermal_stability --source results/resolved/spinors --out run/resolved/spinors
python -m pytest -q tests/test_thermal_stability.py
```

Omitting `--out` writes the two output tables alongside the input tables.
