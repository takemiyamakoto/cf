# Does enlarging the compact four-nucleon basis stabilize the reaction?

The [earlier study](../results/coupled/README.md) changed several basis sizes together and fitted the helium-4 binding again for each choice. Those results cannot isolate the effect of enlarging one part of the wavefunction. This [controlled sequence](../src/cf/nested.py) holds the Hamiltonian, threshold prescription and asymptotic channels fixed. It increases the number of compact four-body states in each orbital and spin block. This tests one source of error in the [projected reaction model](coupled.md#projection-of-the-asymptotic-clusters).

**The scalar approximation for the internal states of separated clusters remains in this sequence.** Keeping every compact direction does not recover the missing asymptotic internal D waves. Neither convergence nor failure of convergence in the compact space establishes what the reaction rate would be with complete internal cluster states.

## What is held fixed

All cases use the [earlier large basis parameters](../results/coupled/scattering/convergence.csv) for the deuteron and mass-three states, with 10 deuteron widths and 6 widths per trimer Jacobi coordinate. The four-body channel basis uses 21 Gaussian ranges up to 12 fm, 72 radial polynomials per channel, a 40 fm boundary and the symmetric threshold correction. The compact Gaussians use the same scrambled Sobol seed of 13 throughout. The three-body strength is fixed from the common triton calculation. We keep the real four-body Gaussian at range 2 fm and strength 49.162492312074974 MeV, inherited from that earlier calibration. The helium-4 energy is now a diagnostic. Refitting it at each step would change the Hamiltonian during the test.

For each spin, the [basis builder](../src/cf/tensor_basis.py) orders the channel columns first, followed by compact correlated Gaussians. Each successive compact basis extends the previous Sobol sequence. For a prefix of size $N$ and spin $s$, keep the first $21 n_s + N$ rows of the contracted operator on that side, where $n_s$ is the number of channels of spin $s$. Apply the corresponding column restriction on the other side. This operation includes all S to D and D to D couplings as well as the norm, central Hamiltonian and four-body term.

The projection onto free radial functions and the symmetric correction depend on the common open-channel basis. We apply them after selecting each prefix. The relative norm cutoff is $10^{-15}$. The solver rejects a prefix if even one direction is discarded by this cutoff. Before this change the earlier calculation used a $10^{-11}$ cutoff, which could remove different linear combinations for each size. The ranks after radial matching are $4(72) + 2N$ for $J=0$ and $7(72) + 4N$ for $J=2$. The [tests](../tests/test_nested.py) check these dimensions, reproduce a small prefix by constructing its matrices independently, and check Ritz eigenvalue interlacing across every consecutive pair of archives.

The norm matrices become increasingly ill-conditioned with size. The smallest metric eigenvalue is recorded for each prefix. Flux conservation and eigenvalue interlacing are consistency checks. They do not bound the errors from roundoff or from omitted wavefunction components.

## How to read the scan

The [sequence](../results/resolved/nested/scattering/sequence.csv) identifies the compact count for each saved pair of boundary solutions. The largest count is called `primary` to select it for detailed crystal replay. This designation carries no accuracy claim.

The [convergence table](../results/resolved/nested/scattering/convergence.csv) reports zero-energy free-beam S factors in keV b. They include the statistical weights of the two incident S waves. Each change compares the larger space to its predecessor, taking the maximum of $|x_N/x_{N'}-1|$ over the indicated observables.

- `max_branch_change` uses the two product totals at threshold.
- `max_partial_change` uses the six separate spin and product contributions at threshold.
- `max_flux_change` uses the six outgoing currents per unit entrance surface amplitude at 41 energies from 0 to 100 eV, in 2.5 eV steps. These currents still require matching to the crystal wave.

The 1% target is a numerical diagnostic chosen for this sequence. A step passes only if **all three** maximum changes are below 0.01. A single small step cannot establish convergence, and this test alone would leave the separate radial and channel truncations unresolved.

## Results

**The reaction failed the convergence test on every increase.** The helium-4 binding changes by about 8 keV on the final increase while the two product S factors grow by factors of 8.69 and 7.64. Ground-state binding alone gives little information about the accuracy of scattering here.

| Compact functions per block | Helium-4 binding, MeV | Proton S(0), keV b | Neutron S(0), keV b | Largest branch change |
|---:|---:|---:|---:|---:|
| 96 | 27.94852 | 114.22 | 135.13 | — |
| 192 | 28.23134 | 171.56 | 207.27 | 53.4% |
| 320 | 28.28050 | 308.89 | 337.51 | 80.1% |
| 448 | 28.29190 | 968.01 | 886.55 | 213.4% |
| 600 | 28.30013 | 8414.18 | 6776.56 | 769.2% |

The final step changed at least one partial S factor by 957% and one unit-surface current by 1289%. For comparison, the earlier large calculation at 600 compact functions with the looser metric cutoff discarded 30 and 26 directions from the two sectors. Keeping those directions changed the two threshold branch values by about 0.5% relative to that earlier calculation. The smallest metric eigenvalue at 600 is about $1.55 \times 10^{-11}$. Neither this comparison nor the small current residuals establish stability beyond the tested sizes.

The largest retained spaces have dimensions 1488 and 2904. There is no reliable limiting reaction rate to extrapolate from these five prefixes. Their crystal results are sensitivity calculations in a projected model.

## Reproduction

Use the [installed checkout](../README.md#run-it) with a C++17 compiler and several GB of memory. Rebuilding the largest primitive matrices dominates the cost. The first command after setting the thread limits builds them once, takes nested prefixes, and diagonalizes the entire retained Hamiltonian at every size. The saved study reused the earlier large calculation’s contracted matrices before their final metric reduction.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m cf.nested --out run/resolved/nested/scattering --jobs 4
cf coupled --scattering run/resolved/nested/scattering --out run/resolved/nested --verify --refine --jobs 4
python -m pytest -q tests/test_nested.py
```

For a crystal rerun using the archived poles, skip the nuclear build and set `--scattering results/resolved/nested/scattering` instead. See [crystal matching](coupled_replay.md) for the energy convention and treatment of spin.
