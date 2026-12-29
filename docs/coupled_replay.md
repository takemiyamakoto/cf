# Crystal replay with coupled nuclear channels

The [coupled replay](../src/cf/coupled_replay.py) uses both spin sectors from each [coupled scattering solution](../src/cf/coupled.py). Each archive supplies the $J=0$ and $J=2$ boundary conditions, matching radii and product energy releases for one nuclear model. The trajectory for a given crystal path and drive is shared across models in the weak-loss approximation.

## Run the calculation

From the repository root, follow [the installation instructions](../README.md#run-it) and run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf coupled --source results/inner --outer results/nonlinear \
  --scattering results/coupled/scattering --out run/coupled \
  --jobs 2 --verify --refine
```

The equivalent module entry point is `python -m cf.coupled_replay`. The command reads the two electronic archives and the paired nuclear responses. It runs independently of the older singlet and first-order tensor results. The `--verify` flag checks the outer energy records against the archived XML. The `--refine` flag repeats selected direct cases with 64 levels, half the spatial step and four times the nominal time resolution.

The `--scattering` directory must contain `primary.npz`. Every `*.npz` file contributes one direct-model variation. When `convergence.csv` is present, its `case` column must match those filenames without the suffix. Each file determines **both** spin responses, so the coupled command has no separate `--singlet` setting.

## From nuclear amplitudes to output energy

The [shared calculation](tensor_replay.md#matching-and-energy-accounting) solves the vibrational problem on each [electronic path](inner_replay.md). At every level $j$ it evaluates the two nuclear responses at the corresponding local energies $E_j-W(R_J)$, removing only the finite part of the crystal potential. Each response supplies its complete entrance logarithmic derivative and partial losses. Transfer through the outer barrier is computed once per distinct radius, then applied separately to the two derivatives. We do not add any previous first-order loss or singlet yield to these responses.

The spin weights remain $1/9$ for $^1S_0$ and $5/9$ for $^5S_2$ for two independent unpolarized sites. Within each exit, the result retains phase coherence between the vibrational levels. The six exit counts add incoherently because the incoming spin sectors form a mixture and the different product spins and species are orthogonal. Elastic scattering does not release fusion energy.

For each variation $v$, the expected count $N_{vc}$ in channel $c$ and the release $q_{vc}$ in eV come from the same modeled response. The positive work $W_+$ comes from the drive. The gross gain is

$$
G_v=\frac{\sum_{c\in J=0}N_{vc}q_{vc}+\sum_{c\in J=2}N_{vc}q_{vc}}{W_+}.
$$

The output credits all nuclear energy, including neutron energy, at unit conversion efficiency. Break-even requires `log10_gain` of at least zero. The separate `log10_recovery` comparison credits returned work. The [conditional bound](exterior.md#a-conditional-check-independent-of-nuclear-input) requires nonnegative real boundary derivatives, fixed outer normalizations and the retained vibrational space. Conclusions depend on the nuclear projection, crystal path and drive model.

## Read and check the results

The [coupled tables](../results/coupled) use the same channel names and units as the [first-order replay](tensor_replay.md#channels-and-spin-weights).

- `levels.csv` records the two matching energies, derivative data and six partial rates for every retained vibrational level. `thermal.csv` averages them at 100 and 300 K.
- `driven.csv` reports the expected counts, energy budget, separate `log10_j0_gain` and `log10_j2_gain`, and combined `log10_gain`. Sum gains on the linear scale.
- `leaders.csv` selects each material's largest direct gain after choosing the finest available outer electronic mesh for each strain and bond.
- `variations.csv` recomputes both sectors for every nuclear case on each direct trajectory. The previous [first-order calculation](tensor_replay.md) held the singlet fixed across variations.
- `refinement.csv` covers selected high-resolution runs. `summary.json` gives the primary release arrays in MeV, radii, leading gains, parity counts and sensitivity checks.

To compare with the first-order calculation, join driven rows on material, strain, bond, mesh, potential variant and phase. At the same setting, subtracting the older `log10_gain` from the new value gives the base-ten logarithm of the gain ratio. The two calculations can differ in their nuclear inputs and truncations as well as in how they treat repeated tensor interactions.

Run `python -m pytest -q tests/test_coupled_replay.py tests/test_tensor_replay.py` to check the archived calculations. The tests vary branching and energy releases in both spin sectors with an analytic gain ratio, independently reconstruct gains and thermal rates, and rerun one electronic path through the command line.
