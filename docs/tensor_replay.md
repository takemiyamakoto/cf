# Tensor transfer in the crystal trajectories

The [replay](../src/cf/tensor_replay.py) recomputes the stretch spectrum and driven density matrix on each [electronic path](inner_replay.md). It reads the [central singlet](four_body.md) and the [tensor quintet](tensor.md) nuclear solutions at the energy of each vibrational level. The forces between nucleons are shared across materials. The crystal determines the barrier, wavefunctions, local collision energies, and work required to drive the pair.

## Channels and spin weights

Two independently unpolarized spin-1 sites give nine equally weighted spin states. The incoming relative S wave admits the symmetric total spins 0 and 2. We weight the corresponding fluxes by $1/9$ and $5/9$. The three spin-1 states require odd relative orbital angular momentum and contribute no S-wave flux. We do not condition the population on being in one of the six symmetric spin states.

| Columns | Incoming D–D | Outgoing partial wave | Products |
| --- | --- | --- | --- |
| `j0_p`, `j0_n` | $^1S_0$ | $^1S_0$ | $p+t$, $n+{}^3\mathrm{He}$ |
| `d1_p`, `d1_n` | $^5S_2$ | $^1D_2$ | $p+t$, $n+{}^3\mathrm{He}$ |
| `d3_p`, `d3_n` | $^5S_2$ | $^3D_2$ | $p+t$, $n+{}^3\mathrm{He}$ |

Here `d1` and `d3` identify the multiplicity of the outgoing D wave. Both draw on the same five incoming spin projections. The tensor interaction permits the change of orbital angular momentum by two units while conserving $J=2$. The two product spins and the two charge channels are orthogonal. We treat the two incoming spin sectors as an incoherent mixture. Only transfer to rearranged clusters counts as fusion.

The sensitivity check for pure spin preparation holds the exterior state, dynamics and work fixed. It allows cost-free spin selection. A pure singlet gives $9Q_0$ and a pure quintet gives $(9/5)Q_2$, where the subscripts denote the already spin-weighted contributions in the tables. These are conditional comparisons for an incident S wave with a fixed spin state independent of vibrational level. The simulation does not model how to prepare those states.

The two nuclear calculations use different truncations. Adding their separate partial contributions estimates the effect of admitting the quintet entrance. The result omits tensor corrections within $J=0$, higher incoming partial waves and changes to the crystal state caused by nuclear loss. These approximations and the treatment of level coherence limit the interpretation of the combined result.

## Matching and energy accounting

For each spin sector $J$, the nuclear surface at $R_J$ receives the local energy $E_j-W(R_J)$, with $W$ the finite part of the electronic potential. The input energy is checked against the 0–100 eV grid. The Coulomb term is included once. The two sectors can have different radii, matching energies and calculated cluster releases. We compute [two exterior transfer coefficients](exterior.md) $P_{Jj},Q_{Jj}$ for each required radius.

For the stationary level $j$ and exit $c$ in sector $J$, the [matching calculation](nuclear.md) gives

$$
 A_{cj}=\sqrt{\frac{2J+1}{9}\frac{\hbar}{\mu}\beta_{cj}}
 \frac{|u_j(M_j)|}{P_{Jj}+Q_{Jj}L_{Jj}}
 \frac{b_{cj}}{|b_{cj}|}.
$$

$L_{Jj}$ and $\beta_{cj}$ include the kinetic coefficient conversion at the surface. The imaginary part of $L_{Jj}$ is minus the sum of the losses over that sector. The units of $\hbar/\mu$ are converted to Å fm per second. $b_{cj}$ supplies the phase of the outgoing wave for unit entrance value. The code uses a factor $\sqrt{5}$ on each quintet amplitude because the existing amplitude routine already includes $\sqrt{1/9}$.

Equilibrium rates are $\lambda_c=\sum_j |A_{cj}|^2 p_j(T)$ with Gibbs populations $p_j$. For each [driven trajectory](dynamics.md) the expected count is $N_c=A_c(\int\rho\,dt)A_c^\dagger$. The integral uses trapezoidal weights in seconds. This allows interference between vibrational levels within each channel. The diagonal comparison removes those off-diagonal terms at readout. At these very small yields the calculation neglects depletion.

Let $q_c$ be the nuclear energy release in eV from the calculation for channel $c$. The gross gain is

$$
 G=\frac{\sum_c N_c q_c}{W_+}=G_{J=0}+G_{J=2}.
$$

$W_+$ sums positive work over the drive. The calculation credits the full nuclear energy release and omits power conversion losses and device overhead. A gain below one falls short of parity even under these assumptions. The recovery comparison divides by net work. The signed incremental comparison subtracts the passive output over the same duration before dividing by $W_+$. An equilibrium rate alone has no corresponding drive gain.

The [conditional bound](exterior.md#a-conditional-check-independent-of-nuclear-input) requires a passive surface with $\mathrm{Re}\,L\ge0$ and fixed exterior normalization. At each level we take the larger of the two rate bounds, with no spin penalty. This bounds their weighted sum because the weights add to $6/9$. Summing over the retained levels and multiplying by the window length and the larger of 4.1 MeV and the largest modeled release gives the output ceiling used in `log10_bound`. This comparison pertains to the retained level space and the stated surface assumptions.

## Reproduction

Follow the [installation instructions](../README.md#run-it), then run from the repository root.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf tensor --source results/inner --outer results/nonlinear \
  --singlet results/nuclear/scattering/primary.npz \
  --scattering results/tensor/scattering --out run/tensor --jobs 2 --verify --refine
python -m pytest -q tests/test_tensor_replay.py
```

The equivalent module command is `python -m cf.tensor_replay` with the same arguments. Both commands read saved electronic and nuclear inputs. Neither command requires a new electronic calculation. `--verify` checks the outer electronic archive against its XML records. Use a fresh output directory for each comparison. The tests use the published tables under [results/tensor](../results/tensor) and check a new single-path replay, independent reconstruction of currents, and a controlled calculation with opposite phases in two orthogonal exit channels.

- `levels.csv` records 40 eigenstates on each of 45 electronic paths for four inner potential choices. Each sector has its own local energy, real boundary derivative, transfer logarithms and losses. `ln_` denotes natural logarithms. The partial rates in s⁻¹ include spin weights.
- `thermal.csv` gives the six partial rates, branch totals, total rate and released energy per second at 100 and 300 K.
- `driven.csv` gives the six expected counts per pair, work, total output and gains for four pulse phases. `log10_j0_gain` and `log10_j2_gain` split the gross gain into spin contributions. Add their antilogarithms to recover the total.
- `leaders.csv` chooses the largest direct gain for each material after retaining the finest available outer electronic mesh at each strain and bond.
- `variations.csv` applies every `*.npz` tensor solution in `--scattering` to each direct trajectory, keeping the singlet fixed. `primary.npz` defines the reference. If present, `convergence.csv` must list the same set of cases.
- `refinement.csv` with `--refine` repeats selected direct paths with 64 levels, half the spatial step and four times the nominal time resolution. Selection includes the fine electronic meshes, slow transitions, and maximum gain and bound in the direct and preferred groups.
- `summary.json` records the two primary radii and release arrays in MeV, each ordered $p+t$ then $n+{}^3\mathrm{He}$, the leading gains, parity counts and sensitivity checks.
