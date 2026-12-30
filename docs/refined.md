# Testing the neutron branch and the electronic grids

The [results](../results/refined/README.md) answer three separate numerical questions. How much do the nuclear solutions differ on the same crystal input? How much does the rate change when the electronic integration grid changes? What fraction of the supplied positive work returns in fusion products? All three use the same driven and thermal protocol as the [previous channel calculation](plateau.md).

## Nuclear basis

For a fixed material, bond, strain, electronic grid, temperature and pulse phase we report $100(\max r/\min r-1)$ over nuclear solutions. Thermal rates have no pulse phase. The 1% test is strict. Taking extrema across distinct settings would measure physical changes as well as numerical sensitivity.

The [earlier scan](../results/plateau/expanded/scattering/sequence.csv) included a nine-length deuteron basis and a 96-function compact basis. The two extremes of the spin-zero neutron rate came from different calculations. Adding solutions while retaining every old one can only preserve or increase the range. The [new scan](../src/cf/refined_nuclear.py) advances the four-point window on both of those axes by one level. It reports the original, updated and combined sets separately at the same original electronic settings in [history.csv](../results/refined/nuclear/history.csv).

| Quantity | Previous | Updated |
|---|---|---|
| Deuteron lengths per S or D component | 9, 10, 11, 12 | 10, 11, 12, 13 |
| Compact functions per block | 96, 128, 160, 192 | 128, 160, 192, 224 |
| Joint basis, first level | 9, 13, 17, 6, 96 | 10, 14, 18, 7, 128 |
| Joint basis, last level | 12, 16, 20, 9, 192 | 13, 16, 20, 9, 224 |

The joint columns count deuteron lengths, trimer length pairs, open widths, closed widths and compact functions, in that order. The last step extends two coordinates. Individual scans of trimer, open and closed basis sizes and the five microscopic joins at 40–44 fm are retained in full. The common reference still has 12, 16, 20, 7 and 192 at 42 fm. Its unchanged parameters make an independent check possible.

The extra Jacobi length is 0.15 fm in both the S and D bases. This short-distance choice improves the isolated deuteron binding energy and D tail, with a small deterioration of the S tail. [Isolated errors](../results/refined/nuclear/scattering/tails.csv) use the same definition and radii as before. No crystal rate enters the isolated calculation. At full size there are 26 deuteron eigenstates, 351 symmetric two-deuteron products and 64 states per trimer. The primitive dimensions are 10,028 for $J=0$ and 13,036 for $J=2$. At the largest joint level the selected dimensions are 4,792 and 6,414, respectively.

For each spin sector we integrate the full restricted norm and Hamiltonian at 42 fm using 40 Coulomb nodes. The restricted [kinetic, angular and interaction integrals](interior.md) precede intrinsic rotation and closed-channel elimination. The rotation includes the finite representation of virtual breakup. Open channels use the earlier two-word conditioning and solve checks. No additional singular values are removed. An exact row embedding recovers the original twelve-length products, including both S and D components. The smaller grid gets its own intrinsic eigenvectors and release energies. Repeating the reference on this subset checks the embedding, the closed-channel solve and the surface transport. See the [validation](../results/refined/nuclear/scattering/validation.csv), [diagnostics](../results/refined/nuclear/scattering/diagnostics.csv) and [transport](../results/refined/nuclear/scattering/transport.csv) tables.

Twenty paired responses are unchanged. Three new pairs isolate the larger deuteron basis, isolate the larger compact basis, and combine both with nine closed widths. The largest basis has no special weight in the span test. This is a local test of a finite, regulated nuclear model with fitted interactions. Numerical stability alone cannot establish the accuracy of the force or a complete four-nucleon continuum solution.

## Two independent electronic grids

Every path starts with the [periodic inner calculation](inner_dft.md) and the [plane-wave outer calculation](nonlinear.md). There are 13 inequivalent moving pairs at each of three strains across ten crystals. Two Pd systems already had an additional shifted mesh at each strain, giving 45 original electronic surfaces on 39 paths. Every completed pair of grids on one path gives a separate exterior calculation. An unfinished set of separations cannot supply a new surface.

### Inner integration

At fixed Γ sampling, basis, Coulomb fit, ionic geometry and 0.20 eV electronic occupation width, the [quadrature driver](../src/cf/inner_quadrature.py) recomputes all 17 separations from zero to 0.40 Å. The three columns give radial × angular points per atom before periodic partitioning. No pruning is requested.

| Level | Metal | Spectator hydrogen | Moving pair center |
|---|---:|---:|---:|
| Base | 36 × 194 | 24 × 110 | 60 × 302 |
| Fine | 50 × 302 | 34 × 194 | 78 × 434 |
| Finer | 60 × 350 | 40 × 302 | 90 × 590 |
| Finest | 70 × 434 | 48 × 350 | 104 × 770 |

The driver checks the cached Hamiltonian, overlap, Coulomb factors and united-center perturbation. It repeats the base energies at zero and 0.20 Å to within $10^{-6}$ eV before using the cache. Every refined knot requires self-consistency. A previous field is only an initial guess. The stored electronic free energy includes entropy. The Coulomb singularity of the active nuclei is treated analytically. The finite part joins by value at 0.20 Å and uses the 0.25 Å sample in the inner slope. This test varies the integration of the density and its gradient. It leaves the Gaussian orbital basis, auxiliary fit, Γ sampling and knot positions unchanged.

The optimized implementation evaluates orbitals in blocks of 5,376 points and stores the orbital index contiguously. This avoids a second full array for a layout conversion. A smaller partition target reduces temporary Becke weight storage. PySCF may keep a complete atom together even when it exceeds that target.

### Outer sampling

The [plane-wave driver](../src/cf/refined_queue.py) increases the half-shifted $m^3$ mesh in steps of two. The first new meshes are $4^3$ for eight crystals and $6^3$ for the two Pd crystals. Each independent geometry gets a new self-consistent PBE calculation with forces, 56/580 Ry cutoffs, the original verified pseudopotentials, 0.20 eV Fermi broadening and a $10^{-7}$ Ry threshold. A copy of the preceding density at exactly that geometry supplies the initial guess. The chemical composition, cell size, smearing, cutoffs, relaxation constraints and prescribed separations remain fixed.

For the two extended displacements related to compressed sites, [symmetry checks](../src/cf/refined_pw.py) require a space-group mapping of all sites and the moving pair, the shifted mesh and the dense and smooth FFT grids. If a half-cell translation falls between FFT nodes we require independent solutions. The earlier [90 controls](../results/refined/symmetry.csv) test both choices against independently solved points. This procedure requires 406 direct path entries at the first new level. Nine share identical equilibrium input decks with another bond, leaving 397 distinct SCFs. Derived points are explicitly labeled. Only direct SCFs have XML. The digest in `seed.json` identifies the starting charge file. Independent verification of that exact byte stream requires the original binary restart.

The published scan stops at 6³ for every path. Finer grids could reorder the crystals. We do not expect them to change the energy conclusion, because the [conditional ceiling](../results/refined/ceilings.csv) stays below 3 × 10⁻⁵¹ on every grid tested, including the coarsest. Errors shared by all grids are also much larger than the 1% target. The next section gives their size.

## Errors that finer grids cannot remove

The grid tests compare runs that share the same pseudopotential, nuclear forces and simplified motion. A stable rate can still be wrong by more than its last step.

**Hydrogen pseudopotential.** The outer curve uses an ultrasoft hydrogen potential down to 0.20 Å. The [isolated D₂ comparison](hydrogen_check.md) places it 0.785 eV above an all-electron calculation there, relative to 1.50 Å. The inner curve gives the moving pair bare Coulomb attraction but joins the outer curve by value, so it inherits the offset. The [sensitivity script](../examples/pseudopotential_sensitivity.py) adds the molecular shift to the latest surface of each path and repeats the rates.

```sh
python examples/pseudopotential_sensitivity.py --out run/pseudopotential.csv --jobs 3
```

Across the 39 paths the best gain rises by a factor of 2.04 to 2.12. The largest shifted gain is 6.81 × 10⁻¹⁰⁰. The [table](../results/refined/pseudopotential.csv) lists every path. An isolated molecule lacks the crystal's electrons and neighbors, so this is a scale for the error. The published gains do not include it.

**Nuclear forces.** The same scattering solutions give zero-energy S factors for a free, unpolarized beam. No D–D reaction data enter the fitted forces, so this comparison is independent.

| Source | Proton S(0), keV b | Neutron S(0), keV b |
|---|---:|---:|
| Largest nuclear basis | 56.4 | 61.9 |
| Range over all 23 solutions | 56.2–56.4 | 61.7–62.0 |
| [Bosch–Hale fit](beam.md#nuclear-reactions) to measurements, at zero energy | 55.6 | 53.7 |
| [Viviani et al.](chiral.md), chiral forces | 50.8 ± 1.9 | 51.0 ± 1.4 |

The neutron branch is 15% above the fit to measurements and the proton branch 1% above. Against the chiral calculation the excesses are 21% and 11%. The spread over nuclear bases is below 1%, which points to the forces and the channels kept in the model as the source of the difference.

**Motion.** The surrounding lattice is held rigid and only one relative coordinate moves. We have not estimated the size of this error.

## Rate test and energy

The [replay](../src/cf/refined_replay.py) rebuilds the electronic potential, 40-level spectrum, exterior transfer, thermal populations, time-integrated coherent density and positive work when an electronic grid changes. Identical exterior inputs share a content-keyed trajectory. As before, the pulse duration and numerical step count follow the vibrational gap. The same phase and temperature are compared across grids, even when the duration changes. The drive deposits work on a single pair. The calculation excludes the cost of producing and maintaining the sample.

Each nuclear response gives six partial rates, the two inclusive product rates and their sum. The pulse rate is the expected count divided by the full pulse duration. The electronic test fixes the nuclear solution and compares $100|r_{i+1}/r_i-1|$. Each axis is tested at the finest available setting of the other. At least three consecutive increases must each change all nine rates by less than 1% for every nuclear solution, all four phases at 300 K and both thermal temperatures (100 and 300 K). The full span over the last four electronic levels is reported separately. Every bond at every strain must pass both axes for a material to pass. A resource limit or missing level leaves the comparison unresolved.

[Leaders](../results/refined/leaders.csv) use the largest joint basis. The common selection uses the finest grid combination completed on every path of that material. The latest selection uses the finest combination for each path individually. Both search all four phases. A partially refined ranking can change as additional grids finish. The gain is $Q=(N_p E_p+N_n E_n)/W_+$ with computed releases and positive pair work. The accompanying [conditional ceiling](../results/refined/ceilings.csv) separately applies the [exterior norm test](window_bound.md) at fixed time and work with a 4.5 MeV allowance per event. It depends on the supplied exterior wavefunctions, assumed short-range dynamics and fixed drive budget. Neither test describes a full electrical system.

## Reproduction

Work from the repository root in an [installed checkout](../README.md#run-it). For the archived calculation, copy only the input directories that exist in the published snapshot. Run the following in a fresh destination.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
d=run/refined
mkdir -p "$d/nuclear"
cp -R results/refined/nuclear/scattering "$d/nuclear/"
for part in inner outer; do
    if test -d "results/refined/$part"; then cp -R "results/refined/$part" "$d/"; fi
done
python -m cf.refined_replay --root "$d" --cache run/exteriors --jobs 2 --verify
python -m cf.refined_compare --root "$d"
python -m cf.refined_figure "$d"
python -m cf.refined_pw controls --checks "$d/symmetry.csv"
```

To rebuild the new microscopic integrals and responses, replace the scattering directory copy with the following step. The earlier 20 unchanged solutions are read from `results/plateau/expanded/scattering`. Their [reproduction instructions](plateau.md#reproduction) cover the older microscopic solves.

```sh
python -m cf.refined_nuclear --out "$d/nuclear" --jobs 6
```

The nuclear driver works on one spin at a time. It writes a temporary memory-mapped file of up to 5.1 GiB, releasing the mapping before factoring the rotated system. Allow memory for all temporary matrices as well. Avoid running more than one nuclear driver at once.

A full electronic extension needs `pip install -e '.[dft]'`, Quantum ESPRESSO with HDF5 support and the [verified UPFs](electronic.md) in `run/pseudo`. Start with the scattering archive and a fresh electronic output directory. Use the following bounded continuation.

```sh
python -m cf.refined_scan --root "$d" --cache run/exteriors --work run/qe-grid \
    --pw pw.x --pseudo run/pseudo --cold --jobs 4 --memory-gib 16 \
    --disk-gib 30 --max-mesh 12 --verify
```

Use `--max-mesh 6` to stop where the published scan stopped.

`--cold` reproduces missing starting densities. To use existing matching restart trees, pass `--nls` and `--nlf` for the original 2³ and Pd 4³ directories. `--integrals` accepts an optional local directory of `matrix.npz` and `fit.npy` files per path. The default recomputes the inner integrals. The first run of the electronic solver is substantially costlier than a rate replay. The outer queue checks the space remaining, reserves an estimated aggregate worker budget, samples worker resident memory and observes macOS memory pressure. A sampled budget overrun stops the children and preserves completed SCFs. The estimate and polling cannot prevent a short transient peak. A `jobs` file in the work directory can lower the worker limit. Zero pauses new launches. A `finish` file lets active SCFs finish and stops new ones. Remove it to resume. Avoid concurrent writers to one work tree. Exit status 2 from the scan means that the configured levels or resources did not establish convergence.

To extend only selected paths, use `python -m cf.inner_quadrature --out "$d/inner" --name PATH` and `python -m cf.refined_queue --work run/qe-grid --pw pw.x --pseudo run/pseudo --cold --name PATH`. Include `--mesh M` to request a specific even outer mesh. Add `--work run/qe-grid` to the rate replay to archive complete new surfaces before the calculation. Repeat `cf.refined_compare` afterward.

## Continuing on a busy Mac

The [macOS supervisor](../src/cf/refined_guard.py) is for an existing calculation with all 39 inner paths, the nuclear responses, and matching original charge densities. It runs a single solver at a time. It also monitors memory during rate calculations. The work directory stores restart files. Keep it separate from the output directory. Use the same paths on restart.

```sh
mkdir -p run/qe-grid
python -u -m cf.refined_guard --work run/qe-grid --root "$d" \
    --cache run/exteriors --nls run/nls --nlf run/nlf \
    --pw "$(command -v pw.x)" --pseudo run/pseudo \
    --memory-gib 8 --disk-gib 16
```

- The supervisor waits until macOS reports normal memory pressure, the one-minute load average is at most twice the logical CPU count and the disk has room. These conditions must hold over two minutes of sampling. The idle process imports only the Python standard library.
- The scanner and solver share a private process group. The supervisor samples their combined resident memory and its own, typically every three seconds. A warning, unreadable pressure or memory reading, or low disk space interrupts the group and triggers another wait. Exceeding the sampled memory budget ends the run. Sampling cannot prevent every transient peak or control other applications.
- Check `run/qe-grid/guard.json` for the latest state, timestamp, process IDs and sampled peak. Creating `run/qe-grid/finish` stops the supervised scan, including any active solver. Remove the file before restarting. Completed self-consistent calculations are validated before reuse. Interrupted points restart from the preceding verified density.
- Quantum ESPRESSO uses [disk_io](https://www.quantum-espresso.org/Doc/INPUT_PW.html#disk_io) set to `nowf` through 8³. From 10³ the queue requests `medium` so multi-point wavefunctions can reside on disk. The queue uses the preceding plane-wave and band counts to estimate how much scratch space it needs. It releases temporary wavefunctions from marked directories after the solver exits, including interrupted runs. The charge density, XML, logs, deck and seed information remain available. The physical settings and numerical thresholds stay fixed.
- The scanner advances by two points per axis and gives priority to the lowest unresolved mesh. Within that mesh it finishes the path with the fewest missing checkpoints first. It updates the rate tables after each complete path. The latest completed comparison is summarized in `$d/scan.json`. An absent summary means that the tables may be incomplete. The supervisor exits successfully only when all ten materials pass both axes. A mesh cap, memory limit or solver error can prevent completion.
- The `--pathwise` scan uses `refined_replay --incremental` internally. Each cached result covers one path, mesh and inner integration grid. The key includes the validated surface, simulation code, numerical settings and nuclear inputs. The routine checks a payload checksum and the identity and length of each table. Once all crystals pass, the scanner repeats the comparison without the rate cache, reusing validated exterior trajectories. To recompute even those trajectories, supply an empty cache to the standalone replay.


### Scratch space for dense meshes

For an even mesh of side $m$, each shifted coordinate has an odd numerator modulo $2m$. The queue reads the crystal rotations from the prior SCF at the same geometry. It accepts signed permutations that preserve this mesh, includes time reversal and checks group closure. For each rotation, a cycle with positive sign product contributes $m$ choices to a fixed point. A negative cycle contributes zero because no odd numerator equals its negative modulo $2m$. Averaging fixed-point counts over the group gives the number of irreducible k points.

The count must reproduce the preceding mesh's recorded number of k points. If the checks fail, the queue reserves space based on $m^3/2$ points. This estimate affects scratch admission only. The solver still computes its own symmetry reduction and uses the original input grid. The queue allows for three complex arrays of the estimated wavefunction size, an extra GiB and the independent host reserve. The supervisor continues to monitor free space during execution.

### Inspecting an ongoing scan

Run `python examples/momentum_progress.py results/refined` to reproduce the [step-by-step table](../results/refined/momentum.md). For live results, substitute the output directory after a completed comparison has written `scan.json`. The report takes the larger of the driven and thermal changes on each path. It counts consecutive passes from the latest comparison backwards and checks them against the per-crystal status. A missing mesh cannot count as a pass.

Once each path has a refined surface, the report also counts the minimum work beyond the completed comparisons. It assumes every future step passes. For each path it counts the directly solved separations on the most recent surface, reusing the same list of indices for each new grid. Paths with the same crystal and strain share their equilibrium calculation. An equilibrium result already available from a different bond at that grid is credited immediately. Individual checkpoints on incomplete paths can reduce the number of new launches. Further failed steps increase the required work.

### Storage control and floating-point diagnostics

The [storage control](../results/refined/storage-control.zip) compares two runs of the same small periodic two-deuteron cell in Quantum ESPRESSO 7.6. The control used 20/160 Ry cutoffs and a 7 bohr cubic cell. It is excluded from the crystal rankings. Each 10³ calculation started from a separate copy of the same 8³ density. The input decks differ only in the storage mode. The `medium` run produced 110 portable wavefunction files. The `nowf` run produced none. The absolute energy difference was 3.89 × 10⁻¹⁵ Hartree and the maximum force component difference was 1.01 × 10⁻¹⁷ Hartree per bohr.

Both storage modes originally reported invalid operations, division by zero, overflow and underflow at exit. The [39-path comparison](../results/refined/momentum.md) has 746 logs in `outer/`, including repeated equilibrium points. The original executable produced 714 logs with the four flags. The other 32 used the corrected build and reported all four flags clear. All 746 XML records had successful status, finite total energies, forces, Fermi levels, eigenvalues and occupations, and residuals below 5 × 10⁻⁸ Hartree. The old logs are preserved. A successful repeat on a subset cannot rule out numerical issues elsewhere.

### Isolating the floating-point signals

The [backend controls](../results/refined/backend-control.zip) contain direct matrix tests, diagnostic call stacks and matched solver outputs. The checks separate several sources of the same flags.

1. [Exact real and complex products](../examples/blas_flags.c) of square all-ones matrices returned the expected integers. At sizes 16 and 64, Apple Accelerate raised all four flags on this Mac. OpenBLAS returned the same answers with none of the four flags. This is consistent with [the Arm SME floating-point status behavior described by NumPy](https://github.com/numpy/numpy/pull/29223). The 1 × 1 products were clean in both libraries.
2. The tiny shifted 2³ calculation used a separate diagnostic executable for each backend. We enabled hardware exceptions individually before MPI startup. The first invalid and zero-division traps were inside Accelerate's complex triangular solve. The underflow trap was in the LAPACK routine DLAGTS. Switching only the BLAS and LAPACK dependency to OpenBLAS 0.3.34 retained the invalid and zero-division traps in `ztrsv_CUN`, called during the generalized Hermitian eigensolve. The binary evaluated both reciprocal ratios before selecting a result. The [source](https://github.com/OpenMathLib/OpenBLAS/blob/v0.3.34/driver/level2/ztrsv_U.c) uses alternative branches. With a real nonzero diagonal, evaluating the unused ratio can divide by zero.
3. The revised build keeps OpenBLAS for matrix products and uses nine [reference LAPACK and BLAS routines](https://github.com/Reference-LAPACK/lapack/tree/v3.12.1) for the affected solves and their callers. These were compiled without fast math or multiply-add contraction. The small calculation completed with all four traps enabled simultaneously in the diagnostic build. The production build [checks the four sticky flags](../examples/qe_flags.c) before shutdown and logs them. It exits unsuccessfully after an invalid operation, a division by zero or an overflow. Underflow does not stop the run. It keeps the normal Fortran exit diagnostics. It also checks that OpenBLAS reports one thread.

The archive's `trace/` directory contains selected diagnostic lines. The tags `diagnose`, `openblas` and `strict` denote Accelerate, OpenBLAS alone and OpenBLAS with the reference routines. The suffix is the exception mask, with bits 1, 2, 4 and 8 for invalid, zero division, overflow and underflow. Zero leaves traps off. The absence of a trap in one test cannot establish that every historical signal came from the same operation.

### Matched electronic controls

The new runs used the original input decks and verified starting charge files. The two-deuteron control and the expanded PdD equilibrium geometry exercise the same file formats as the scan. The PdD equilibrium forces vanish by symmetry. The nonzero forces in the small cell provide a separate comparison. The limits for these checks were 5 × 10⁻⁸ Hartree for energy and 10⁻⁶ Hartree per bohr for any force component. The first three matched runs passed without warnings. The fourth compares the published ZrD₂ point with the original executable. Two other runs of that point recorded [underflow](#an-intermittent-underflow-flag).

| System | Grid | Storage | Absolute energy change (Ha) | Largest force component change (Ha/bohr) |
|---|---:|---|---:|---:|
| Two deuterons | 10³ | nowf | 1.55 × 10⁻¹⁴ | 3.15 × 10⁻¹⁸ |
| Two deuterons | 10³ | medium | 1.13 × 10⁻¹⁴ | 7.90 × 10⁻¹⁹ |
| PdD at +2% strain | 6³ | nowf | 4.66 × 10⁻¹² | 0 |
| ZrD₂ at +2% strain | 6³ | nowf | 1.99 × 10⁻¹³ | 3.46 × 10⁻¹⁵ |

The comparison checks electronic energies and forces. Those tolerances are separate from the three successive 1% rate tests. The [test suite](../tests/test_qe_controls.py) checks the matched inputs, seed digests, finite output data and differences. The [exception tests](../tests/test_qe_flags.py) inject each flag separately. They check that the first three stop the run and that underflow is recorded without stopping it.

### An intermittent underflow flag

An earlier version of the check stopped the run on any flag. It ended the scan at the equilibrium point of ZrD₂ at +2% strain, after the electronic solution had converged. Only underflow was set. That flag means a result too small for normal double precision was rounded. It does not mark an invalid value.

We ran the point four times from the same input deck and starting density. The energies agree within 2.84 × 10⁻¹³ Hartree and the forces within 3.46 × 10⁻¹⁵ Hartree per bohr.

| Run | Executable | Underflow flag |
|---|---|---|
| Stopped scan | Corrected build, stops on any flag | Set |
| Repeat | Corrected build, logs underflow | Set |
| Published point | Same executable as the repeat | Clear |
| Control | Original Accelerate build | Set, with the other three |

The second and third rows used identical inputs and the same program, so the flag does not depend on the calculation alone. A diagnostic run with the underflow trap enabled finished without a trap, and we have not located the source. The [control archive](../results/refined/underflow-control.zip) holds the three unpublished runs. Every point must still converge, with finite forces and charge density, before the queue accepts it.

### Rebuilding for Apple Silicon

This is a local, single-process build for the conda-forge arm64 QE package `qe-7.6-mpi_mpich_hf18eed4_4` with its original static libraries and modules, OpenBLAS 0.3.34, GNU Fortran 16.2 and Apple clang. It requires Xcode command line tools. Use the original [QE 7.6 main program](https://github.com/QEF/q-e/blob/qe-7.6/PW/src/pwscf.f90). The [build script](../examples/build_pw_openblas.sh) checks the main program and [nine source digests](../examples/reference_lapack.sha256) before compiling. It downloads the individual files from the reference LAPACK release unless `CF_LAPACK_SOURCES` names a directory already containing those files. No third-party solver binaries are distributed here.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p run/checked
curl -fsSL https://raw.githubusercontent.com/QEF/q-e/qe-7.6/PW/src/pwscf.f90 \
    -o run/checked/pwscf.f90
examples/build_pw_openblas.sh "$QE_PREFIX" "$GFORTRAN" \
    run/checked/pwscf.f90 run/checked/pw.x
python -m pytest -q tests/test_qe_flags.py tests/test_qe_controls.py
```

Set `QE_PREFIX` to the QE environment directory and `GFORTRAN` to the compatible compiler path. Pass the new executable as `--pw run/checked/pw.x` to the supervisor. The script creates a separate executable and refuses to overwrite an existing file. The exact matrix test must pass before the build proceeds. To repeat the Accelerate comparison on the same platform, compile `examples/blas_flags.c` with `clang -O2 -std=c11 -framework Accelerate`. The program prints CSV and returns 1 on incorrect entries or any of the four monitored flags. Only this isolated test clears flags immediately before each product.
