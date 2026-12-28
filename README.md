# cf · Deuterium in crystals

Can phase-controlled vibrations in a crystal bring two deuterons close enough for fusion to pay for the drive?

**No tested structure reached energy break-even.** This repository contains a quantum simulation of a driven deuterium pair, a periodic crystal search and the numerical evidence behind that finding. The result applies to the particular models and inputs below. It cannot rule out every possible material or predict a reactor's electrical output.

## New calculation with crystal-specific electronic screening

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

### Reproduce the main results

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
| [Radial quantum mechanics](docs/pair.md) | Vibrational eigenstates and normalized short-distance contact using a matched, logarithmic Numerov solution under the Coulomb barrier |
| [Open quantum dynamics](docs/dynamics.md) | Two pulses, level populations, off-diagonal coherences, detailed-balance relaxation, dephasing and time-integrated contact |
| [Frozen phonon](docs/frozen.md) | Optional periodic PySCF calculation of a TiD₂ optical mode from the curvature of the electronic free energy |
| [Isolated D₂ molecule](docs/molecule.md) | Independent molecular potential giving 4.0 × 10⁻⁶⁴ s⁻¹ under the historical convention, compared with a theoretical 3 × 10⁻⁶⁴ s⁻¹ |
| [2025 beam experiment](docs/beam.md) | Detector geometry, counts, power balance, bare cross sections and a separate energy-loss calculation |

The [2025 experiment](https://www.nature.com/articles/s41586-025-09042-7) used an energetic ion beam. Its reported detector rate implies about 6.15 nW of primary fusion power for 15 W of beam input. Our independent pure-D⁺ transport approximation **overpredicts the count rate by a factor of 65**. Neither beam calculation calibrates a bound pair in a crystal.

## Where the model is uncertain

The largest uncertainty is the potential between the equilibrium separation and nuclear contact. The simulator uses a harmonic restoring force and a screened Coulomb core with matched curvature. In the original scan the screening length was a trial input. Changing it from 0.20 to 0.60 Å shifted the best result by about **40 orders of magnitude**. Numerical refinement of the original leading case changed the gain by about 0.013%. The precision of the numerical method does not imply comparable accuracy for a real material.

A [periodic electronic-structure check](docs/frozen.md#pilot-result-and-sensitivity-of-the-pair-model) on cubic TiD₂ gave 104.65 meV for one optical mode. Using this in place of 100.45 meV reduced that case’s modeled gain by a factor of about 50. The pilot used a coarse electronic grid. It tests a local vibrational scale, leaving the tunneling potential uncalibrated.

The rate calculation follows one relative coordinate at a time. It assumes maximal visibility of interference between vibrational levels at contact. Different lattice sites contribute separate probabilities. The three-dimensional wave calculation checks geometric compatibility independently. It does not establish which patterns are resonant, stable or experimentally excitable. Lattice relaxation, collective quantum dynamics, defect chemistry, electronic rearrangement at close approach and measured decoherence rates would be needed for a material-specific prediction.

[Apache License 2.0](LICENSE)
