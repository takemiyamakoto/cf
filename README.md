# cf · Deuterium in crystals

Can phase-controlled vibrations in a crystal bring two deuterons close enough for fusion to pay for the drive?

**No tested structure reached energy break-even.** This repository contains a quantum simulation of a driven deuterium pair, a periodic crystal search and the numerical evidence behind that finding. The result applies to the particular models and inputs below. It cannot rule out every possible material or predict a reactor's electrical output.

## Updated nuclear basis and electronic grids

**The spin-zero neutron spread was 0.975832% in the updated 23-solution scan.** Advancing the deuteron and compact basis windows replaced three coarse cases with three larger ones. The full historical range remains 1.124944%. The same 40–44 fm radius tests are included.

**Electronic convergence is still open.** All 39 paths passed the inner integration test and reached the 4³ momentum mesh. Of 34 paths now at 6³, 3 passed the latest momentum step. The test requires three consecutive passes on each path. The largest gain on the latest grids was **3.27 × 10⁻¹⁰⁰** for PdD, with 1 required for break-even. The ranking remains provisional.

[Rates and energy balance](results/refined/README.md) · [Momentum steps](results/refined/momentum.md) · [Grid comparison](results/refined/grids.png) · [Convergence by crystal](results/refined/coverage.csv) · [Methods and reproduction](docs/refined.md)

## Earlier channel and matching-radius study

**The six product rates passed the local 1% convergence test in all ten crystals.** The new calculation recomputes the microscopic integrals at five matching radii from 40 to 44 fm. It resolves longer outgoing waves and orthogonalizes the open radial functions without dropping modes. The largest radius step changed a partial rate by 0.234%, down from 1.21% in the earlier study. The largest change across all seven scans was 0.619%.

The [23 nuclear solutions](results/plateau/expanded/scattering/convergence.csv) include a simultaneous expansion to 24 deuteron states, 64 states per trimer, 20 open widths, nine closed widths and 192 compact functions per block. Each driven and thermal channel was within 0.778% of the largest basis at the same crystal setting. The spin-zero neutron channel spanned 1.125% between the two most widely separated solutions. These are local checks of a finite model with fitted forces.

**No net energy gain.** On the finest available electronic meshes, the best direct pulse was in TiD₁.₅ with adjacent vacancies. On the largest simultaneous nuclear basis it supplied 0.01154 eV per pair and returned an expected 8.41 × 10⁻¹⁰³ eV in products, a gross gain of **7.29 × 10⁻¹⁰¹**. Including coarse meshes and alternative potentials gave a maximum of 3.75 × 10⁻⁸⁹ for the reference calculation. Break-even requires 1. Electronic mesh sensitivity remains substantial.

[Results for all ten crystals](results/plateau/README.md) · [Six-channel comparison](results/plateau/convergence.png) · [Largest-basis rates](results/plateau/largest_rates.csv) · [Methods and reproduction](docs/plateau.md)

## Earlier direct interior integrals and energy balance

**None of the ten crystals reached break-even.** With the direct four-body calculation the highest gross gain across 109 nuclear solutions on the finest available electronic grids was **9.05 × 10⁻¹⁰¹**. Break-even requires 1. On the [largest combined grid](results/interior/joint.csv), the leading TiD₁.₅ drive supplied 0.01154 eV per pair in 406 fs and returned an expected 8.48 × 10⁻¹⁰³ eV in fusion products, a gain of 7.35 × 10⁻¹⁰¹.

The [interior calculation](docs/interior.md) integrates kinetic, angular and interaction terms inside both channel boundaries **before** eliminating excited and virtual breakup channels. It uses fitted nuclear interactions and finite bases. The 22 scans include a combined test with 20 deuteron states and 64 states per trimer. The [50-digit readout](results/interior/expanded/joint_precision.csv) checks the crystal calculation using the same electronic and pulse inputs.

**Total driven and thermal rates met the 1% test in all ten crystals.** The largest change across six combined scans was 0.4185%. Five scans also passed in every individual channel. Moving the matching radius from 32 to 33 fm changed the spin-zero thermal proton rate by 1.21%, so that earlier grid failed the individual-channel test. The step sizes measure local stability only. A [separate fixed-work check](results/interior/README.md#an-energy-check-that-does-not-require-a-converged-nuclear-rate) gives an estimated gain ceiling of 1.55 × 10⁻⁴⁴ or less for the same 760 pulse windows, conditional on the initial crystal states and exterior dynamics.

[All ten crystals](results/interior/README.md) · [Gains and rates](results/interior/gains.csv) · [Convergence tests](results/interior/stability.csv) · [Operator examples](results/interior/expanded/scattering/operators.csv) · [Reproduction](docs/interior.md#reproduction)

![Changes in driven and thermal rates with the nuclear basis and matching radius](results/interior/convergence.png)

## Earlier two-sided projection and the energy balance

**The highest gross gain across 72 nuclear solutions on the finest available electronic grids was 1.10 × 10⁻¹⁰⁰.** Break-even requires 1. In the reference calculation, TiD₁.₅ with adjacent vacancies led the ten crystals with 7.97 × 10⁻¹⁰¹. Its 406 fs pulse supplied 0.01154 eV per pair and returned an expected 9.20 × 10⁻¹⁰³ eV of fusion energy. No setting reached break-even, including those on coarser grids.

**Absolute rates still depend on the matching radius inside the nuclear calculation.** The [projection study](docs/restricted.md) tests a cutoff on both sides of the microscopic correction. Its internal basis scans passed the 1% driven test at two joins, but some thermal channels and the radial scans failed. The most accurate projection on [12 individual overlaps](docs/restricted_overlap.md) failed the shifted-energy test in every configuration tried. An independent 80-digit calculation traced the failure to the kinetic term.

[Results for all ten crystals](results/restricted/README.md) · [Convergence tests](results/restricted/stability.csv) · [Repeat the calculation](docs/restricted.md#precision-and-reproduction) · [Uncut reduced matrices](results/restricted/reduced/)

![Scalar accuracy and positivity compared with the remaining radius dependence](results/restricted/projection.png)

## Earlier study of larger internal bases and independent matching radii

**The highest gross gain on the finest available electronic grids was 7.94 × 10⁻¹⁰¹.** Break-even requires 1. The best drive in TiD₁.₅ with adjacent vacancies supplied 0.01154 eV per pair over 406 fs. Its expected fusion energy was 9.16 × 10⁻¹⁰³ eV. Across all 720 standard settings, including coarser electronic grids and alternative potentials, the highest gain was 4.09 × 10⁻⁸⁹.

**Absolute rates remain unconverged for all ten crystals.** The [paired calculation](docs/paired.md) grew the internal basis from 20 to 26 deuteron states and from 112 to 136 states per three-body cluster. At fixed deuteron basis, the last three trimer increases passed the 1% test for every crystal. The combined cluster and closed-width scans still failed. The ten-width spin-two overlap has a negative direction, so the primary comparison uses nine closed widths and 448 compact functions per block.

The simulator now keeps two words per four-body matrix element and refines all inverse moments. Moving the exterior Coulomb surface preserved reaction currents to high precision. Moving the **inner join** from 26 to 27 fm changed the primary driven rates by 3.33%. The 50-digit crystal check uses existing electronic, vibrational and work inputs. The [results](results/paired/README.md) cover 65 nuclear solutions, 11,700 driven comparisons and 5,850 thermal comparisons.

![Reaction factor versus the inner join and positivity checks for different radial bases](results/paired/matching.png)

[Reproduce the calculation](docs/paired.md#reproduction) · [Results by crystal](results/paired/README.md#what-the-best-drive-returns) · [Convergence tests](results/paired/stability.csv) · [Precision audit](results/paired/expanded/precision_audit.csv)

## Earlier higher-precision integrals and larger nuclear bases

**The best gross gain on the finest available electronic grids was 7.88 × 10⁻¹⁰¹.** Break-even requires 1. In TiD₁.₅ with adjacent vacancies at 2% expansion, the modeled drive supplies 0.01154 eV per pair over 406 fs. The expected fusion output is 9.09 × 10⁻¹⁰³ eV. A larger calculation with additional cluster states and a selected compact basis gave a gain of 7.90 × 10⁻¹⁰¹. The highest gain across all 720 standard settings, including coarse grids and alternative potentials, was 4.06 × 10⁻⁸⁹.

The [integral calculation](docs/integrals.md) uses two-word arithmetic for all deuteron-pair matrix elements, mixed precision for the other four-body blocks and 50 decimal digits for radial matching corrections. The original spin-two overlap failed after the radial correction at 24 fm. Moving that join to 26 fm restored all ten closed widths. On the largest combined grid we kept all cluster states and selected extra compact functions by their independent contributions to the overlap.

**No crystal has a converged absolute rate.** All ten passed the three-step 1% test for compact functions through 1,792 per block and for closed-channel widths. The internal cluster grid and the join radius still affect rates appreciably. The [results by crystal](results/integrals/README.md) include 56 nuclear solutions, 10,080 driven comparisons, 5,040 thermal comparisons and a separate energy check under fixed crystal and drive assumptions.

![Driven and thermal rate sensitivity to nuclear inputs, with a one percent stability threshold](results/integrals/sensitivity.png)

[Reproduce the study](docs/integrals.md#reproduction) · [Rates by drive](results/integrals/expanded/driven.csv) · [Stability by crystal](results/integrals/crystals.csv) · [Overlap checks](results/integrals/expanded/scattering/margins.csv)

## Earlier mixed-precision solve with virtual breakup

**The best gross gain on the finest available electronic grids was 8.12 × 10⁻¹⁰¹.** Break-even requires 1. In the leading TiD₁.₅ case, the drive supplies 0.01154 eV per pair over 406 fs and the expected primary fusion output is 9.37 × 10⁻¹⁰³ eV. Even the largest gain in the full set of 720 settings, including coarse grids and alternative potentials, was 4.18 × 10⁻⁸⁹.

The [earlier scattering calculation](docs/expanded.md) includes virtual excitation of either or both deuterons and of the three-nucleon clusters. It uses all eigenstates of the selected finite S and D wave bases, a pivoted factorization, higher-precision residuals and a 50-digit boundary inversion. The underlying integrals use double precision and the nuclear forces are fitted.

Increasing the compact four-nucleon basis to 1,600 functions per block gave stable rates on that sequence for all ten crystals. **The absolute rates remain unconverged.** Changing the internal cluster grids, the closed-channel widths or the radial interface still fails the three-step 1% test. The [results by crystal](results/continuum/README.md) separate these effects and explain why the energy conclusion holds under the tested assumptions.

![Energy gain for each crystal and stability of four driven quantities as the compact basis grows](results/continuum/stability.png)

[Rebuild the calculation](docs/expanded.md#scans-and-reproduction) · [Reuse the archived nuclear solutions](docs/extended_replay.md) · [Virtual breakup channels](docs/continuum.md) · [Solver checks](results/continuum/expanded/scattering/diagnostics.csv)

## Earlier scattering with bound clusters and internal S and D waves

The [bound-cluster calculation](docs/spinors.md) keeps every component of each selected deuteron, triton and helium-3 wavefunction during the collision. We increased the compact four-nucleon basis from 48 to 896 functions per block and separately varied the internal cluster and relative-motion bases. The calculation still uses finite clusters, incomplete breakup channels and fitted nuclear interactions.

**The absolute rates remain unconverged.** The final increase changed the total driven rate by 0.95% and the spin-two energy contribution by 1.23%. None of the 180 direct drives or ten undriven materials passed the 1% test over three successive compact basis increases. Nearly dependent basis functions limit further refinement in double precision.

The [results by crystal](results/resolved/README.md) cover 720 driven settings. On the finest available electronic grids, TiD₁.₅ with adjacent vacancies at 2% expansion gave the largest ratio of primary fusion energy to positive drive work, **6.60 × 10⁻¹⁰¹**. Even the [conditional upper bound](results/resolved/README.md#why-the-energy-conclusion-is-stronger-than-the-rate-estimate) for arbitrary nuclear interactions inside 50 fm stays below break-even for the same exterior model and drives.

![Driven gain by crystal and rate stability as the nuclear basis grows](results/resolved/stability.png)

After [installation](#run-it), replay the bound-cluster model and the projected control from the archived scattering solutions, or [rebuild the nuclear matrices](docs/spinors.md#reproduction).

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for family in nested spinors
do
    cf coupled --scattering "results/resolved/$family/scattering" --out "run/resolved/$family" --verify --refine --jobs 4
    python -m cf.thermal_stability --source "run/resolved/$family"
done
python -m cf.resolved_compare --source run/resolved --out run/resolved
```

## Earlier coupled calculation with projected clusters

The [coupled nuclear calculation](docs/coupled.md) lets incoming and outgoing waves interact repeatedly, including transitions back into the entrance channel. We solved the retained S and D waves together for both spin sectors and matched them to the local energies and screened barriers of ten crystal structures.

**No net gain appeared in either rerun.** On the finest available electronic grids, the leading pair was TiD₁.₅ with adjacent vacancies at 2% expansion. Holding the previous force strengths and channels fixed gave **4.39 × 10⁻⁹⁹** units of primary fusion energy per unit of positive drive work. Refitting the forces and including additional channels gave **9.04 × 10⁻¹⁰⁰**. These are 90.4 and 18.6 times the first-order result respectively. Break-even requires 1.

The absolute rates are uncertain. The calculation uses fitted effective forces and projected cluster states. It overpredicts a free-space reaction benchmark and fails to converge as the nuclear basis grows. A [separate check](results/coupled/README.md#what-if-the-nuclear-model-is-wrong) finds that too little of the wave reaches nuclear distances even if the interaction inside 50 fm is left unspecified, subject to the stated crystal and drive assumptions.

![Matched energy gains for ten crystals with a single tensor transition and two repeated-interaction models](results/coupled/gains.png)

After [installation](#run-it), replay both runs using the archived electronic and nuclear solutions.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf coupled --out run/coupled --verify --refine --jobs 2
cf coupled --scattering results/coupled/fixed/scattering --out run/coupled/fixed --verify --refine --jobs 2
python -m cf.window_bound --source run/coupled --out run/coupled --jobs 2
python -m cf.coupled_compare --source run/coupled --earlier results/tensor --out run/coupled
```

[Results and limits](results/coupled/README.md) · [Rebuild nuclear matrices](docs/coupled.md#reproduction) · [Crystal calculations](docs/coupled_replay.md) · [Ten structures](results/coupled/comparison_leaders.csv) · [720 comparisons](results/coupled/comparison.csv) · [Thermal rates](results/coupled/thermal.csv) · [Nuclear variations](results/coupled/scattering/convergence.csv)

## Earlier first-order tensor calculation

The [tensor calculation](docs/tensor.md) allows two deuterons with total spin 2 to produce a proton and a triton or a neutron and helium-3. It computes four outgoing D-wave amplitudes using a four-nucleon Hamiltonian. A measured deuteron property fixes the tensor strength independently of D–D fusion. The model includes one tensor interaction in the amplitude. Higher-order terms and other partial waves remain uncertain.

**The leading return increased by 6.70× and remained about 100 orders of magnitude below break-even.** Adding the tensor channel to the singlet gave **4.86 × 10⁻¹⁰¹** units of fusion energy per unit of positive drive work in TiD₁.₅ with adjacent vacancies at 2% expansion, using the preferred electronic grids. The crystal barrier still makes reaching nuclear distances extraordinarily unlikely. The energy budget credits the full primary reaction energy.

![Singlet, tensor, and combined energy gain in ten crystals](results/tensor/gains.png)

After [installation](#run-it), rerun the calculation from the archived electronic paths and nuclear solutions.

```sh
cf tensor --out run/tensor --verify --refine --jobs 2
python -m cf.tensor_figure --source run/tensor --out run/tensor
```

[Results and checks](results/tensor/README.md) · [Rebuild nuclear matrices](docs/tensor.md#reproduction) · [Crystal matching](docs/tensor_replay.md) · [Ten structures](results/tensor/leaders.csv) · [All drives](results/tensor/driven.csv) · [Thermal rates](results/tensor/thermal.csv)

## Earlier singlet calculation and published comparison

The [four-nucleon calculation](docs/four_body.md) follows two protons and two neutrons as a deuteron pair rearranges into a proton and a triton or a neutron and helium-3. We match the outgoing reaction flux to each crystal's screened potential at 40 femtometres. The calculation uses a low-energy nuclear Hamiltonian fixed by other scattering and binding data. It uses no fitted D–D reaction rate.

**All 720 driven cases fell below break-even.** For the leading TiD₁.₅ pair on the finest available outer electronic grid, the calculated spin-singlet contribution returned **7.26 × 10⁻¹⁰²** units of fusion energy per unit of positive drive work. A separate [published tensor-inclusive calculation](docs/chiral.md) used with the earlier contact approximation gave **1.25 × 10⁻¹⁰⁰** at the same drive settings. Break-even requires 1.

This earlier calculation covers the spin-singlet reaction only. The central nuclear interaction omits a major tensor-driven transition from the spin-quintet channel. The published comparison includes that transition. The two results overlap and must not be added. The [study](results/nuclear/README.md) also tests how much changing the nuclear response could help under explicitly stated assumptions about the exterior crystal and drive.

![Modeled singlet and tensor-inclusive gains and conditional ceilings for all ten crystals](results/nuclear/gains.png)

After [installation](#run-it), use the archived nuclear and electronic calculations to repeat the crystal runs offline.

```sh
cf nuclear --out run/nuclear --verify --refine --jobs 2 --plot
python -m cf.window_bound --source run/nuclear --out run/nuclear --jobs 2
```

[Full report](results/nuclear/README.md) · [Rebuild nuclear matrices](docs/four_body.md#reproduction) · [Crystal matching](docs/nuclear.md) · [Level fluxes](results/nuclear/levels.csv) · [Driven cases](results/nuclear/driven.csv) · [Thermal rates](results/nuclear/thermal.csv)

## Earlier study of the potential below 0.20 Å

**The best gross gain rose from 7.86 × 10⁻¹⁰¹ to 1.35 × 10⁻¹⁰⁰.** The increase was 72% at the same drive settings. Both values use the finest available outer electronic grid for each pair and strain. The leading case was TiD₁.₅ with adjacent vacancies at 2% expansion. The simulation credits all primary fusion energy, including passive reactions, and counts only positive drive work. Break-even requires a ratio of 1.

The [periodic electronic calculation](docs/inner_dft.md) replaces the earlier quadratic extrapolation in all ten crystals. It solves for the electron density as two bare deuteron charges approach, including the limit where both charges occupy one position. We calculated 17 separations for each of 39 distinct pair and strain combinations. The [nuclear simulation](docs/inner_replay.md) interpolates the finite energy between those points and includes the diverging Coulomb repulsion separately.

![Energy gains and changes relative to the previous extrapolation in all ten crystals](results/inner/gains.png)

In unstrained cubic TiD₂ the energy cost at 0.10 Å fell from 107.15 to 105.41 eV. At 0.01 Å the cost still exceeds 1,390 eV. The extra screening changes the probability of tunneling but leaves a large barrier. The inner calculation uses a single crystal momentum, Γ. The outer calculation uses other grids and pseudopotentials. These approximations limit the accuracy of the material ranking. This earlier study used the contact model to convert short-range probability into a rate.

After [installation](#run-it), replay the potentials and energy balances offline.

```sh
cf inner --out run/inner --verify --refine --jobs 2 --checks --plot
```

[Results and limitations](results/inner/README.md) · [Rebuild the electrons](docs/inner_dft.md#reproduction) · [Potentials](results/inner/points.csv) · [Driven cases](results/inner/driven.csv) · [Independent numerical checks](results/inner/checks.csv)

## Earlier electronic calculation down to 0.20 Å

The [constrained electronic calculations](docs/nonlinear.md) move two deuterons toward each other in a crystal and solve for the electron density again at each separation. The resulting free energies and forces determine the potential in the nuclear equation. The method also recalculates the vibrational levels and retunes the two pulses to the lowest transition.

The [study](results/nonlinear/README.md) covers all 13 distinct nearest-pair paths in the ten ordered cells at −2%, 0 and +2% strain. Six additional palladium paths check the electronic grid. The 534 periodic solutions feed 180 driven cases using the calculated curves and 900 cases testing changes to the curves. A separate set of 540 undriven calculations covers 100 and 300 K.

![How the bonding charge and energy change when two deuterons approach in titanium deuteride](results/nonlinear/approach.png)

In cubic TiD₂ the electron response is strongly nonlinear. At 1.10 Å, the change in bonding density adds **0.099 electrons** inside a sphere of radius 0.50 Å at the midpoint. A straight-line extrapolation gives 0.029 electrons. The calculation subtracts the contribution of moving isolated atomic densities. Even with this redistribution, the energy rises by 1.78 eV at 1.10 Å and by 38.15 eV at 0.20 Å.

**The highest direct gain using the finest available grid for each pair and strain was 7.86 × 10⁻¹⁰¹.** This occurred in TiD₁.₅ with adjacent vacancies, 2% expansion and a second pulse at 0°. The pulses raised the expected count by a factor of 166 over the undriven pair. That still amounted to only 2.48 × 10⁻¹⁰⁹ reactions per pair in 406 fs. Even including coarser grids and every tested variation of the potential, the largest gain was 5.08 × 10⁻⁸⁹. Break-even requires a gain of 1.

Gross gain divides primary fusion energy by positive work delivered to one pair. It credits all passive fusion, assumes perfect energy delivery and ignores auxiliary costs. Recomputing the electronic response changes both the barrier and the drive frequency, so the gain difference from earlier scans cannot be attributed to the charge response alone.

![Modeled gain by crystal with sensitivity to the extrapolated potential](results/nonlinear/gains.png)

In this earlier study the electronic calculations stop at 0.20 Å. Below that separation the model keeps the point-charge repulsion and extrapolates the finite part. The [isolated-molecule comparison](docs/hydrogen_check.md), [doubled-cell calculations](docs/size_check.md) and [electronic grid checks](results/nonlinear/README.md) quantify several sources of uncertainty. The most favorable material depends on those approximations.

After [installation](#run-it), replay the saved energy curves and the fusion simulations offline.

```sh
cf nonlinear --source results/nonlinear --out run/nonlinear --jobs 2 --refine --plot
```

[Rebuild with Quantum ESPRESSO](docs/nonlinear.md#reproduction) · [Charge and energy data](results/nonlinear/points.csv) · [Barrier diagnostics](results/nonlinear/barrier.csv) · [Driven cases](results/nonlinear/driven.csv) · [Passive rates](results/nonlinear/thermal.csv)

## Earlier calculation with crystal-specific screening lengths

[Quantum ESPRESSO](docs/electronic.md) supplied periodic Kohn–Sham bands and spatial electronic densities of states for all 10 crystal models at −2%, 0 and +2% strain. Six extra k-point meshes tested numerical sensitivity. The calculated bulk screening lengths spanned **0.274–0.536 Å**. The previous best-case assumption of 0.20 Å was outside that range.

We reran the two-pulse simulation at 300 K. **All 720 driven cases fell below break-even**, including the sensitivity checks. Gain here is expected primary fusion energy divided by positive work delivered to a pair. Break-even requires a gain of 1.

Each material–strain combination uses its finest available electronic mesh for the comparison below. The full [screening report](results/screened/README.md) includes the other meshes, occupation-width checks and energy accounting.

![Screening lengths and maximum drive energy gains from DFT-based inputs](results/screened/comparison.png)

| Screening treatment | Highest modeled gain using the finest available mesh | Leading cell |
| --- | ---: | --- |
| Bulk density of states | 8.3 × 10⁻¹⁰² | Unstrained PdD₀.₇₅ |
| Periodic local density of states | 3.0 × 10⁻¹¹¹ | TiD₁.₅, third vacancy arrangement, 2% compression |
| Lindhard short-wavelength response | 2.1 × 10⁻¹⁰⁵ | Unstrained PdD₀.₇₅ |

The bulk model extends the calculated response to slowly varying electric fields down to atomic distances. A second calculation allows the local response to vary across the primitive cell. A third calculation reduces the response at short wavelengths. Differences between these models and changes under electronic mesh refinement make the material ranking uncertain. **The calculation determines the long-wavelength screening from first principles. The short-distance barrier remains approximate.**

Use the archived bands and fields to repeat the screening calculation and fusion runs after installation.

```sh
cf screened --source results/screened --out run/screened --jobs 2 --refine --plot
```

The full [method and reproduction guide](docs/electronic.md) includes instructions to rebuild the inputs with Quantum ESPRESSO. [Screening data](results/screened/response.csv) · [Driven results](results/screened/driven.csv) · [Thermal results](results/screened/thermal.csv)

## Original search using trial screening lengths

![Gain by structure and screening assumption, plus phase controls for PdD at 75 percent loading](results/reference/overview.png)

The [original search](results/reference/summary.json) covered **10 ideal structures, 180 thermal cases and 360 driven cases**. A further [64 sensitivity runs](results/reference/audit.json) varied nine physical inputs. All fell below parity.

In the original search, the largest calculated ratio of fusion energy to positive drive work was **1.1 × 10⁻⁷⁹**. This occurred in ordered PdD₀.₇₅ with 2% linear compression, a 37 meV vibrational quantum, an assumed screening length of 0.20 Å, a 300 K bath and a second-pulse phase of 180°. Both strain and screening are at the boundaries of the search. The result gives no evidence that this material would maintain those conditions.

| Question about this case | Result |
| --- | ---: |
| How far apart are nearest deuterons at equilibrium? | 2.799 Å |
| How much positive work enters one pair in the 1.117 ps window? | 1.618 meV |
| How many fusions are expected per pair in that window? | 4.90 × 10⁻⁸⁹ |
| How much does driving change the expected count relative to thermal equilibrium? | +49.4% |
| How much does retaining the phase terms change it at the *same populations*? | +0.0287% |
| What is the gain after subtracting passive fusion in the same window? | 3.65 × 10⁻⁸⁰ |
| What gain would break even? | 1 |

Most of the calculated increase comes from populating excited states. The direct interference contribution is small after averaging over the pulses and relaxation. In a separate 16-phase test, the highest yield was just 0.28% above the mean yield over those phases. Increasing the count and reducing the work cost favor different settings.

The numerator credits all primary fusion energy, including escaping neutrons. The denominator assumes perfect coupling, no auxiliary costs and no recovery of negative work. Sustaining compression, cooling, loading, reinitializing the sample and generating electricity are outside this budget. For each window the code reports positive work, net work, energy left in the pair, heat and the first-law residual.

## Run it

Use Python 3.11 or newer. The reference used Python 3.12. This is a [SHA-256 Git repository](https://docs.github.com/en/repositories/creating-and-managing-repositories/about-repositories#about-sha-256-repositories). Use a Git client with SHA-256 support.

```sh
git clone https://github.com/takemiyamakoto/cf.git
cd cf
git rev-parse --show-object-format
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -e '.[dev]'
cf catalog
cf scan --quick --out run/quick --plot  # small example of the original scan
python -m pytest -q
```

For pinned dependencies use `uv sync --locked --python 3.12 --extra dev` and prefix commands with `uv run --locked`. The optional periodic electronic structure calculation needs the `dft` extra. The package is also runnable as `python -m cf`.

### Reproduce the original scan

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cf scan --out run/reference --jobs 2 --progress --plot
cf audit run/reference --jobs 2
cf waves --mesh 6 --out run/reference
cf trace --material PdD075 --strain -0.02 --screening-a 0.2 --phase-deg 180 \
    --steps-per-cycle 40 --arrays --out run/reference/trace
cf benchmark
```

The scan writes CSV tables, machine-readable settings, independent checks and an overview plot. Use `cf plot run/reference` to regenerate the figure. See the [output guide and convergence study](docs/validation.md) for units, numerical diagnostics and the meaning of each field. Workers process independent cases. Small floating-point and eigenvector differences are expected between platforms.

### Investigate another structure

```sh
cf scan --plan examples/palladium.json --out run/palladium --plot
cf trace --cif examples/tid2.cif --quantum-mev 100.45 --arrays --out run/from-cif
```

A CIF must describe one ordered periodic structure. All hydrogen isotope sites are treated as D. Supply an independent vibrational energy estimate. The solver cannot infer it from a CIF. Use `cf trace --help` to change the shell, force, phase, detuning, temperature, pulse duration, lifetimes, efficiency or overhead. To drive a custom set of structures in Python, use the [crystal API](docs/crystals.md) and [pair solver](docs/pair.md).

## Physical model and checks

| Component | What it computes |
| --- | --- |
| [Periodic cells](docs/crystals.md) | Literature-based lattice inputs, periodic D–D shells and symmetry reduction of 28 two-vacancy patterns into 3 distinct cells |
| [Collective displacement search](docs/waves.md) | Compatible bond stretches in three dimensions across 2,160 wave vectors, with a separate analytic bound |
| [Finite displacements](docs/nonlinear.md) | Self-consistent electronic energies and forces for every distinct nearest D–D bond |
| [Short-distance potential](docs/inner_dft.md) | Periodic electronic free energies through coalescence and a separate [isolated molecule check](docs/united_atom.md) |
| [Charge redistribution](docs/redistribution.md) | Changes in the bonding density, axial profiles and deviations from the linear approximation |
| [Tensor reaction](docs/tensor.md) | Spin-quintet transfer to four D-wave exits, calibrated to the deuteron D/S ratio |
| [Combined energy balance](docs/tensor_replay.md) | Six outgoing fluxes and full driven dynamics per crystal |
| [Singlet reaction](docs/four_body.md) | Antisymmetrized four-nucleon calculation of spin-singlet D–D transfer into two product channels |
| [Matching and energy](docs/nuclear.md) | Per-level reaction flux, independent channel energies, spin weights and benchmarks |
| [Conditional gain ceilings](docs/window_bound.md) | Finite-time comparison with altered nuclear dynamics and a separate [surface calculation](docs/exterior.md) |
| [Radial quantum mechanics](docs/pair.md) | Vibrational eigenstates and normalized short-distance contact using a matched, logarithmic Numerov solution under the Coulomb barrier |
| [Open quantum dynamics](docs/dynamics.md) | Two pulses, level populations, off-diagonal coherences, detailed-balance relaxation, dephasing and time-integrated contact |
| [Frozen phonon](docs/frozen.md) | Optional periodic PySCF calculation of a TiD₂ optical mode from the curvature of the electronic free energy |
| [Isolated D₂ molecule](docs/molecule.md) | Independent molecular potential giving 4.0 × 10⁻⁶⁴ s⁻¹ under the historical convention, compared with a theoretical 3 × 10⁻⁶⁴ s⁻¹ |
| [2025 beam experiment](docs/beam.md) | Detector geometry, counts, power balance, bare cross sections and a separate energy-loss calculation |

The [2025 experiment](https://www.nature.com/articles/s41586-025-09042-7) used an energetic ion beam. Its reported detector rate implies about 6.15 nW of primary fusion power for 15 W of beam input. Our independent pure-D⁺ transport approximation **overpredicts the count rate by a factor of 65**. Neither beam calculation calibrates a bound pair in a crystal.

## Where the model is uncertain

The electronic potential, nuclear partial waves and coupling to the drive all limit a physical prediction. The two earlier studies used a harmonic restoring force and a screened Coulomb core with matched curvature. The two most recent calculations join two sets of constrained free energies at 0.20 Å. The nuclear calculation uses the resulting crystal potential outside its reaction surface. In the original scan the screening length was a trial input. Changing it from 0.20 to 0.60 Å shifted the best result by about **40 orders of magnitude**. Numerical refinement of the original leading case changed the gain by about 0.013%. The precision of the numerical method does not imply comparable accuracy for a real material.

A [periodic electronic-structure check](docs/frozen.md#pilot-result-and-sensitivity-of-the-pair-model) on cubic TiD₂ gave 104.65 meV for one optical mode. Using this in place of 100.45 meV reduced that case’s modeled gain by a factor of about 50. The pilot used a coarse electronic grid. It tests a local vibrational scale, leaving the tunneling potential uncalibrated.

The rate calculation follows one relative coordinate at a time. It allows interference between vibrational levels within a given product channel. The newest calculation retains the relative phases at the reaction surface. Different lattice sites contribute separate probabilities. The three-dimensional wave calculation checks geometric compatibility independently. It does not establish which patterns are resonant, stable or experimentally excitable. Lattice relaxation, collective quantum dynamics, defect chemistry, convergence tests of the electronic basis and crystal momentum grids and measured decoherence rates would be needed for a material-specific prediction.

[Apache License 2.0](LICENSE)
