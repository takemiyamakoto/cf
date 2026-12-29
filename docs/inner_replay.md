# From periodic electronic energies to the D–D contact rate

The [replay](../src/cf/inner.py) replaces the previous quadratic continuation below 0.20 Å with the finite part of a [periodic electronic calculation](../src/cf/inner_dft.py). The calculation includes the united-atom limit and the nuclear solver's innermost grid point. The short-distance electronic contribution comes from each crystal. The nuclear reaction still uses the [low-energy contact model](pair.md).

## Matching the two calculations

The [outer paths](nonlinear.md) give total free energies and forces at separations down to 0.20 Å. For a given outer path let $d$ be its initial D–D separation and $V_o(r)=F_o(r)-F_o(d)$ its energy cost. Define $C=e^2/(4\pi\epsilon_0)$ in eV Å. The corresponding finite contribution is $W_o(r)=V_o(r)-C/r$.

For the same fixed cell, pair and strain, take the inner [energy records](../results/inner/periodic) in hartree. At each separation they supply

$$
f(r) = F_{\mathrm{electronic}}(r) + E_{\mathrm{ions,regular}}(r).
$$

The regular ion term retains all periodic interactions except the bare repulsion between the chosen nuclei in the same cell. At $r=0$ the two nuclear charges give a single charge of $+2e$ for the electrons. Only $f(0)$ is finite. The point-charge potential itself diverges.

The electronic methods use different bases, pseudopotentials and reciprocal-space grids. Their absolute energy zeros may differ. For a matching radius $a$ use differences within the inner calculation and anchor them at the matching outer knot. Writing $E_h$ for the hartree in eV gives

$$
W_i(r_j) = W_o(a) + E_h \left[f(r_j)-f(a)\right],
\qquad
V(r) =
\begin{cases}
C/r + W_i(r), & 0<r<a,\\
V_o(r), & r\ge a.
\end{cases}
$$

The replay interpolates $W_i$ between the computed knots. It adds the singular repulsion once. The finite part has zero slope at the origin by exchange symmetry of the two nuclei along the fixed axis. The [isolated two-electron calculation](united_atom.md) is a separate diagnostic. It contributes no term to this potential.

The archive spans 13 distinct nearest-pair geometries in ten crystals at three strains. Each of the 39 inner paths uses the Γ point and 17 separations from zero through 0.40 Å, including $10^{-8}$ Å. Where two outer grids are available, both use the same inner data. The two copies differ in their outer energy anchors, vibration spectra and driving frequencies. The six finer palladium grids only test sampling of the **outer** potential. A comparison of the two grids cannot establish convergence of the inner electronic calculation.

## Four matched runs per path

| Variant | Join | Treatment below the join |
| --- | ---: | --- |
| `direct` | 0.20 Å | Shape-preserving cubic Hermite interpolation with local PCHIP slopes and zero derivative of the finite part at zero |
| `join040` | 0.40 Å | Same interpolation, using the longer overlap region for the inner potential |
| `cubic` | 0.20 Å | Local interpolation through 0.001 Å, then a cubic spline clamped to the local slope at 0.001 Å and the outer slope at 0.20 Å |
| `quadratic` | 0.20 Å | The original [quadratic continuation](nonlinear.md) run again as a control |

The direct interpolation uses the next inner sample at 0.25 Å to estimate the left derivative at 0.20 Å. The energy is continuous. The two methods can disagree about the slope. The diagnostic `join_slope_jump_ev_a` is $V_o'(a)-V_i'(a)$ in eV/Å. The cubic comparison enforces a continuous derivative at the join. Keeping local slopes at the very smallest separations prevents deep sub-ångström numerical noise from propagating across many decades of radius. The `join040` variant measures sensitivity to which calculation describes 0.20–0.40 Å and where the zero of the inner curve is set.

## Rates and energy accounting

For each of the 45 outer paths and four variants the code recomputes the [radial states](pair.md) and [driven dynamics](dynamics.md) on the combined potential. This covers 180 direct driven cases, 360 driven variations and 180 driven quadratic controls. Each uses one of the four relative phases of the second pulse at 300 K. There are also 360 undriven cases at 100 and 300 K. The driven runs use the [same time resolution and coupling prescription](nonlinear.md) as the preceding study.

Gross gain is primary fusion energy divided by positive drive work. It counts passive reactions and assumes perfect delivery without overhead. Incremental gain subtracts the expected reactions for the same duration without a drive. Both refer to one selected pair. The lattice remains fixed outside this pair, and the bath and drive remain model inputs.

The regular radial solution begins at $10^{-8}$ Å with the point-Coulomb cusp condition. The singular point interaction and the reaction coefficient from the experimental low-energy S factor approximate nuclear contact. Computing the electronic free energy through coalescence does not establish the strong-interaction potential, nuclear charge distributions or the actual reaction rate in a crystal. A separate [semiclassical integral](../src/cf/barrier.py) splits the suppression exponent at the electronic knots, retaining the 0.20 Å boundary across all variants for comparison. This exponent is a diagnostic and contributes no additional multiplier to the rate.

## Reproduce the replay

From the repository root after [installation](../README.md#run-it), run the following command with the base dependencies. The stored inputs allow an offline replay.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.inner --source results/inner --outer results/nonlinear \
    --out run/inner --jobs 2 --verify --refine
python -m cf.inner_checks --source results/inner --out run/inner
python -m cf.inner_figure --source run/inner --out run/inner
```

The loader checks the record identity and radii, PBE occupation width, electron count, solver residual and free energy reconstructed from its components. The `--verify` option also reconstructs the outer energies and force projections from Quantum ESPRESSO XML. The `--refine` option repeats selected direct calculations with 64 states, a 0.0015 Å radial step and four times the nominal time resolution. The selection includes all six finer outer grids, slow transitions, the largest upper-level contact fraction and the leading direct cases with and without a preference for the finer grid.

The following example computes only the first archived pair. To combine independent runs, pass a list of matched records and the corresponding concatenated lists of thermal, driven and barrier rows to `aggregate`.

```python
from cf import approach, inner

task = next(approach.datasets())
record = inner.load_path("results/inner", "results/nonlinear", task, verify=True)
thermal, driven, barrier = inner.run_path(record)
summary = inner.aggregate([record], thermal, driven, barrier, "run/one-pair")
print(summary["variants"]["direct"]["best"]["log10_gain"])
```

## Reading the outputs

- `points.csv` has 17 rows per outer path. The raw `finite_ha` column retains the inner energy zero. The column `aligned_finite_ev` gives the inner result aligned at 0.20 Å, even in the overlap region. Each model's finite and total energy columns give its actual piecewise potential. The total is blank at zero. The `difference_ev` column compares the direct finite part with the quadratic control.
- `checks.csv` compares energy changes from 0.20 Å with independent inward, basis, spatial grid and crystal momentum calculations. The changes use each solver’s own energy at 0.20 Å.
- `barrier.csv` has one row per path and variant. The column `finite_000_ev` gives the finite contribution at coalescence. The energies at 0.10 and 0.20 Å include the Coulomb term. The `below_020_fraction` column gives the fraction of the ground-state semiclassical exponent inside 0.20 Å.
- `driven.csv` and `thermal.csv` retain the original simulation fields. The columns `log10_gain_change` and `log10_rate_change` compare each run with the matching quadratic case at the same outer grid and phase or temperature. Raise 10 to the reported change to obtain the ratio.
- `leaders.csv` gives the largest direct gain per material after choosing the finest available outer mesh separately for each strain and bond. In `summary.json`, the `variants` entries apply the same mesh selection. The `all_direct`, `all_new` and `all_rows` entries pool both outer grids for the direct model, three new models and all four models respectively.
- `refinement.csv` is written when requested. The 64-state rows omit the change relative to the quadratic model because that comparison uses 40 states. The refinement summary gives the largest change in log₁₀ gain at fixed electronic input.
