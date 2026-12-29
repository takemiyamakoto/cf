# Replaying a nuclear basis scan with fixed crystal trajectories

The [cached replay](../src/cf/extended_replay.py) uses the same [coupled equations and energy accounting](coupled_replay.md) as `cf coupled`. It avoids solving the same vibrational motion hundreds of times when the nuclear wavefunctions change. It applies only to the weak-loss treatment used in this study, with both nuclear surfaces at 40 fm. If reaction loss affects the motion or if a new nuclear calculation changes the crystal potential, this separation needs to be revisited.

## What carries over

For one electronic path, potential variant and vibrational mesh, the archived inputs are the vibrational energies, spectrum diagnostics, three logarithmic propagation factors from the [exterior equation](exterior.md), work and heat accounting, and the complex density matrix integrated over the full pulse sequence for each phase. Off-diagonal elements retain the effects of coherence. For each orthogonal product channel $c$, the expected number of reactions per pair in the window is

$$
N_c = a_c \left[\int_0^\tau \rho(t)\,dt\right]a_c^\dagger .
$$

The [matching step](../src/cf/tensor_replay.py) recomputes the complex row $a_c$ using the selected nuclear solution at every local vibrational energy. All reaction phases, branch and spin rates, energy releases and energy gains are calculated again. The thermal calculation evaluates Gibbs weights at 100 and 300 K. Its [independent basis scan](thermal_stability.md) uses the saved exterior factors to check the primary rates and expand each direct setting to all nuclear cases. The free outgoing waves may be shared for identical thresholds and local energies. The nuclear poles and boundary vectors vary between cases.

A standard run evaluates 45 electronic paths with four potential variants, 40 vibrational levels and four phases. This gives 720 driven windows and 360 equilibrium settings, of which 180 windows and 90 equilibrium settings use the direct potential. Every nuclear variation is evaluated on that direct subset. With `--refine` the solver selects the finer 64-level cases again using the current primary response. The comparison with the [previous bound-cluster study](../results/resolved/README.md) used ten refined paths and 40 refined windows. The complete local energy range over the 190 exterior calculations was 36.13–49.13 eV.

## Cache checks

Each cache key covers the complete electronic record, potential variant, mesh, drive plan, matching radius, work fields, relevant source files and NumPy and SciPy versions. The data are numeric arrays and an identifier in NPZ format. Object deserialization is disabled. A missing entry is computed from scratch. Invalid entries stop the run. The solver checks the identifier, array types, shapes, finiteness, energy ordering, wavefunction diagnostics, pulse duration, positive work, integrated trace, Hermiticity and positive semidefiniteness within numerical tolerances. These checks detect common mistakes. They cannot authenticate externally supplied arrays. Use a local cache from your own run. To force recomputation, supply an empty cache directory or use the standard solver below.

On the study machine, replaying the 21 earlier nuclear cases reproduced all seven primary output files and both thermal comparison files in [the previous archive](../results/resolved/spinors) byte for byte. [Regression tests](../tests/test_extended_replay.py) also start with a fresh crystal trajectory, compare the direct results with that archive, and reuse the same work budget after replacing the nuclear Hamiltonian. Last-digit variations can occur across numerical libraries and hardware.

## Reproduction

After [installation](../README.md#run-it), start from a fresh output directory. Copy the archived nuclear solutions into it or generate a new `scattering` directory there.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=run/continuum/expanded
mkdir -p "$out"
cp -R results/continuum/expanded/scattering "$out/"
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache run/continuum/exteriors --verify --refine --jobs 4
python -m cf.thermal_stability --source "$out"
```

For a separate calculation without reading the cache, use the standard command with the same scattering solutions. Both runs use the underlying periodic electronic archives. The `--verify` flag reconstructs the outer path energies and forces from their original solver XML.

```sh
control=run/continuum/uncached
mkdir -p "$control"
cp -R "$out/scattering" "$control/"
cf coupled --scattering "$control/scattering" --out "$control" --verify --refine --jobs 4
python -m cf.thermal_stability --source "$control"
```
