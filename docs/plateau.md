# Resolving the six D–D product rates

The [previous combined test](interior.md#testing-the-largest-grid) gave a 1.21% change in the thermal $J=0$ proton channel from 32 to 33 fm. The total rate changed much less. This calculation checks each product separately, with the same positive-work budgets, the same [crystal trajectories](extended_replay.md) and the same [regulated interaction](coupled_nn.md). The [results](../results/plateau/README.md) report the residual dependence.

## What changes when the surface moves

The microscopic matching radius $a$ is where the calculation switches from interacting, antisymmetrized clusters to separated point charges. At each of 40, 41, 42, 43 and 44 fm we recompute the [restricted four-body integrals](interior.md), including orbital kinetic energy, tensor and central forces, three-body terms and Coulomb energy. The restrictions on both channel separations precede the change to intrinsic eigenstates. All included closed states enter the energy-dependent inverse. No element of the previous 33 fm scattering matrix supplies a boundary condition for these solves.

The [Coulomb map](surface_transport.md) then expresses each answer at the same 40 fm readout surface, going **inward** for $a>40$ fm. This undoes the free propagation for the comparison. It does not undo the change in the interacting region. Three checks distinguish the two operations.

1. [Pointwise matching](../results/plateau/expanded/scattering/transport.csv) at 0, 40 and 100 eV checks current conservation and the polynomial transport for each fixed microscopic solution. The [native coefficients](../results/plateau/expanded/scattering/native) are stored as well as the coefficients after transfer.
2. The [finite potential survey](../results/plateau/transport.csv) uses knots, stationary points and endpoints of each direct electronic interpolant over 40–44 fm. Write $d=4$ fm and use the state $(u,d u')$ in the scaled independent variable $(r-40\,\mathrm{fm})/d$. The matrix for the entrance equation has off-diagonal entries $1$ and $d^2(V-E)/\kappa$. If the finite part varies by $\Delta V$, freezing it changes the latter by at most $\epsilon=d^2\Delta V/\kappa$. With both matrix norms bounded by $M$, variation of constants gives $\|\Delta T\|_\infty\leq\epsilon e^M$. This absolute bound holds at fixed mass and charge for this interpolant. It does not constrain errors in the electronic data or directly bound rate errors.
3. The [native comparison](../results/plateau/native_transport.csv) recomputes the exterior transfer to each actual join, then repeats all six readouts with that local potential. It compares with the standard 40 fm answer at identical work, temperature and phase. This includes a convention change. The crystal and nuclear D–D kinetic coefficients are about 20.7601 and 20.735 MeV fm², with Coulomb coefficients 1.439965 and 1.44 MeV fm. The [test](../src/cf/plateau_transport.py) also includes discretization effects. The [six native rates](../results/plateau/native_rates.csv) also give an independent [radius scan](../results/plateau/native_channels.csv) with no relocation.

## Resolving tails and outgoing waves

Two controls guide the choice of basis.

- **Isolated deuteron.** The [tail calculation](../src/cf/tail_accuracy.py) evaluates the S and D components at physical proton–neutron separations 15–46 fm in 0.5 fm steps. This distance is $\sqrt{2}$ times the internal Jacobi coordinate. It differs from the matching radius. The old ten-length basis puts the D component on the wrong side of zero at 33 fm. For 12 geometrically spaced Jacobi lengths we minimize the largest of the relative S and D amplitude errors against the same-force radial solution and the binding-energy shortfall expressed numerically in keV. The endpoints are 0.455372 and 9.258975 fm. The weighting and fit interval are modeling choices. The [tail errors](../results/plateau/tails.csv) include the fitting data. Neither the crystal gain nor a fusion cross section enters this fit.
- **Separated waves.** The [radial calculation](../src/cf/radial_accuracy.py) solves $(H-E)u=f$ with $f=r^{\ell+1}\exp[-r^2/(2\sigma^2)]$ for $\sigma=1,2,3,5$ fm. If $v$ is a regular solution and $L$ is the exterior logarithmic derivative, Green's identity gives $u(a)=\int_0^a vf\,dr/[\kappa(v'(a)-Lv(a))]$. The [control](../results/plateau/expanded/scattering/radial.csv) compares this value with a Gaussian Galerkin solution at the same release, for neutral and charged products in S and D waves and the zero-energy D–D channel. For products the squared-amplitude ratio is the current ratio. The entrance has no outgoing current at zero energy. These high-precision, uncoupled tests include smaller radii where the full four-body problem can be ill-conditioned.

The new relative grid keeps the first 15 lengths from [the earlier grid](../src/cf/paired_basis.py) and replaces 15, 22 and 36 fm by 14.1, 16.6, 20, 27 and 42 fm. Exponents are inverse squared lengths. The [small interacting pilot](../results/plateau/pilot.csv) holds the intrinsic grid at six deuteron lengths and nine trimer length pairs, six closed widths, 128 compact functions per block and 32 Coulomb nodes. It tests the earlier grid, the extended grid without 16.6 fm, and all 20 lengths in $J=0$. These diagnostics informed the production interval. Stability there does not imply invariance at every possible join.

## Conditioning the open channels

At a larger join one needs more functions for the outgoing oscillations. The restricted Gaussians can be close to linearly dependent. For each physically open channel $c$, form the actual restricted norm block $N_{cc}=L_c L_c^T$ after the intrinsic rotation. Construct $T$ with diagonal blocks $L_c^{-1}$ and identity on the remaining coordinates. Use the two words of each entry in the 50-digit Cholesky factorization and triangular inverse. Return the inverse to two words for the transformations

$$
N'=TNT^T,\qquad H'=THT^T,\qquad B'=TB.
$$

This also transforms the couplings to the closed and compact coordinates. In exact arithmetic $B'^T(H'-E N')^{-1}B'=B^T(H-E N)^{-1}B$. Each open diagonal block becomes the identity. No rank cutoff, eigenvalue clipping or rescaling of reaction currents is used. A nonpositive block, poor identity check or failed full solve stops the production driver. The [tests](../tests/test_plateau_study.py) include an overlap that loses rank if its low word is dropped.

The change improves linear algebra after integration. The underlying spatial moments, angular factors and geometry still use binary64. Two-word contractions and iterative refinement cannot recover errors already present there. The [diagnostics](../results/plateau/expanded/scattering/diagnostics.csv) include the worst condition number of the original channel blocks in the infinity norm, the smallest relative pivot, maximum entrywise identity defect and full inverse checks. The [entrance screen](../results/plateau/expanded/scattering/screen.csv) checks leading widths 15 through 20 in isolation. Those are different subsets from the open scan below.

## Nuclear and crystal comparisons

The [schedule](../src/cf/plateau_study.py) uses a shared reference. Each of the first six sequences changes one coordinate, keeping the others at that reference. Identical points are solved only once.

| Quantity | Values | Reference |
| --- | --- | ---: |
| Microscopic radius (fm) | 40, 41, 42, 43, 44 | 42 |
| Deuteron S and D lengths | 9, 10, 11, 12 | 12 |
| Length pairs per trimer | 13, 14, 15, 16 | 16 |
| Open radial functions | 17, 18, 19, 20 | 20 |
| Compact functions per block | 96, 128, 160, 192 | 192 |
| Closed radial functions | 6, 7, 8, 9 | 7 |

A seventh sequence raises **all five basis sizes at once** at 42 fm. Level 1 takes the first entry in every basis row, level 2 the second, and so on. The last level coincides with the nine-closed-width point. This additional test checks interactions among changes that single-axis tests can miss. The 29 entries in the seven sequences correspond to 23 distinct nuclear solutions.

The 40-node Coulomb quadrature is fixed. For internal subsets the deletion rule minimizes isolated energies, then recomputes spectra, ground-state coefficients and reaction releases. The open scan retains the five outer lengths, inserting indices 4, 9 and 1 in that order. The pilot separately tests changing the outer lengths. Closed widths follow [the existing order](../src/cf/interior_study.py). With 24 deuteron states the symmetric D–D product has 300 states. Each trimer has 64 states. Each closed width carries 299 D–D excitations and 63 excitations for each of the $J+2$ product channels. These are finite representations of virtual breakup. The primitive dimensions are 8,944 and 11,888. The full selected dimensions at the reference are 3,419 and 4,725, increasing to 4,269 and 5,827 at nine closed widths.

Each paired nuclear solution is used on all 45 direct paths in ten crystals. In each exit channel $c$ the pulsed event count is the quadratic form of the complex amplitudes with the time-integrated density matrix. This retains coherence among entrance levels. Thermal rates use Boltzmann populations. Distinct product counts add. We test both charges of $^1S_0$ from $J=0$ and of $^1D_2$ and $^3D_2$ from $J=2$, plus the proton and neutron sums and the total. The mean driven rate divides the count by the entire pulse duration. Gross gain divides all expected fusion energy, including the background, by positive work on the pair.

The [channel scan](../src/cf/channel_stability.py) compares fixed settings, including phase, temperature, strain, bond and mesh. For successive rates the metric is $100|r_{i+1}/r_i-1|$. The established criterion requires three successive changes below 1% at the end of each scan. We also report **every** step, including 40 to 41 fm, and the stronger $100(\max r/\min r-1)$ over each scan and over all solutions at a fixed setting. The maximum over crystal settings comes last. As a further comparison, `max_deviation_from_largest_pct` takes $100|r/r_{\rm largest}-1|$ over all 23 solutions, using the last combined level as denominator. The [largest-basis table](../results/plateau/largest_rates.csv) holds the reference pulse fixed and rebuilds its energy output from the six partial counts and the releases of that level. The [gain range](../results/plateau/gains.csv) instead reselects the best pulse on the finest available mesh for each nuclear solution. No tolerance is applied to differences in the ordering of pulses.

The [historical comparison](../results/plateau/previous.csv) repeats the older joint calculation and the current reference at the same 270 settings. The previous totals and gains are checked against their earlier 50-digit readout. Here changes have signs. Several nuclear inputs change at once, so this comparison measures the size of the revision and cannot isolate a radius effect.

## Reproduction

Use an [installed checkout](../README.md#run-it) with a C++17 compiler. Work from the repository root with a fresh output directory. The production driver processes one primitive grid and one spin at a time. Four binary64 arrays of dimension 11,888 require 4.21 GiB on their own. Reserve additional memory for primitive rotations, basis subsets, factorization and run-time workspaces. Both normalization and intrinsic rotations use tiles to limit temporary memory. The precision kernel reuses a panel of output columns while retaining the order of the summation for each entry. Run one study driver at a time on a memory-constrained machine. The worker count controls threads within a matrix calculation. The production rerun finished the solves one group at a time with a 16 GiB working budget after the original concurrent integration jobs caused a memory warning. Peak observed resident memory during the grouped solves was 10.54 GiB with memory-mapped primitive inputs. This measurement excludes the construction of the raw integrals. Only small response coefficients and controls are distributed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
root=run/plateau
out="$root/expanded"
mkdir -p "$out"
python -m cf.tail_accuracy --fit "$root/tails.csv"
python -m cf.plateau_pilot --out "$root"
python -m cf.plateau_study --out "$out/scattering" --jobs 5
```

For a crystal-only rerun, replace the three Python commands with `cp -R results/plateau/expanded/scattering "$out/"`. The radial control alone can be repeated with `python -m cf.plateau_study --out "$out/scattering" --radial-only`. Continue with the same commands in either case.

```sh
python -m cf.extended_replay --scattering "$out/scattering" --out "$out" \
    --cache "$root/exteriors" --jobs 6 --verify --refine
python -m cf.thermal_stability --source "$out"
python -m cf.resolved_compare --source "$root" --out "$root" --series expanded
python -m cf.channel_stability --source "$out" --cache "$root/exteriors" --jobs 5
python -m cf.plateau_transport --out "$root" --native --cache "$root/exteriors"
python -m cf.precise_replay --source "$out" --cache "$root/exteriors" --jobs 6
python -m cf.plateau_history "$root" --cache "$root/exteriors"
python -m cf.plateau_report "$root"
python -m cf.plateau_figure "$root"
```

The cache stores common crystal wavefunctions, exterior transfers, integrated density matrices and work. The [50-digit check](../src/cf/precise_replay.py) repeats the reference readout with these fixed inputs. The [conditional energy comparison](window_bound.md) uses the existing 50 fm cut and initial tail norm estimates, with 4.5 MeV allowed per event here. It verifies all 760 durations and work budgets against the rerun before computing the gain ceilings.
