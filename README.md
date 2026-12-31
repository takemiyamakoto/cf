# cf · Deuterium in crystals

Can phase-controlled vibrations in a crystal bring two deuterons close enough for fusion to pay for the drive?

**No tested structure reached energy break-even.** This repository contains a quantum simulation of a driven deuterium pair, a periodic crystal search and the numerical evidence behind that finding. The result applies to the particular models and inputs below. It cannot rule out every possible material or predict a reactor's electrical output.

## See it in 3D

[![A glowing pair of deuterons between palladium atoms and their electron shells](docs/viewer.png)](https://takemiyamakoto.github.io/cf/viewer.html)

**[Open the 3D viewer](https://takemiyamakoto.github.io/cf/viewer.html)** in your browser. The deuteron pair follows its calculated motion. Every other atom vibrates as calculated at room temperature, inside its calculated electron shells. You can rotate each crystal and switch between all 39 crystal paths and four pulse phases. Below the picture, the page explains how the idea is meant to make power and why it does not. The [viewer notes](docs/viewer.md) explain what is calculated and what is only drawn. To use it offline, download [docs/viewer.html](docs/viewer.html) and open the file.

## Current result

**Electronic convergence is still open.** All 39 paths passed the inner integration test and reached the 4³ momentum mesh. From 4³ to 6³, 3 of 39 paths passed. The test requires three consecutive passes on each path. The largest gain on the latest grids was **3.27 × 10⁻¹⁰⁰** for PdD, with 1 required for break-even. The ranking remains provisional.

[Rates and energy balance](results/refined/README.md) · [Momentum steps](results/refined/momentum.md) · [Grid comparison](results/refined/grids.png) · [Convergence by crystal](results/refined/coverage.csv) · [Methods and reproduction](docs/refined.md)

**The scan stops at 6³.** Finer grids could reorder the crystals, but we do not expect them to change the energy conclusion. The [conditional gain ceiling](results/refined/ceilings.csv) allows any nuclear behavior inside 50 fm for the modeled potentials and drives. It is 1.2 × 10⁻⁵² on the latest grids and never exceeds 2.9 × 10⁻⁵¹ on any grid tested, including the coarsest.

**PdD's lead is fragile.** It appears only at +2% strain, the edge of the tested range, where the calculated vibration softens to 24 meV from 35 meV in the unstrained crystal. Rates on that path fell by a factor of up to 2.7 × 10⁹ between the first two grids, then rose by up to 6.2 on the last step.

![Electronic grid sensitivity and energy return for ten crystals](results/refined/grids.png)

## What would it take to break even?

**No crystal route we tested comes close.** The [break-even study](docs/breakeven.md) compares ten routes and shows what closes the gap.

- **Lighter pairs.** Replacing one deuteron with a proton raises the gain by 13 to 15 powers of ten. The best is an upper estimate of [1.8 × 10⁻⁸⁶](docs/isotopes.md).
- **Harder drives.** The strongest drive tried reaches about 2 × 10⁻⁶⁷ in D–D pairs. It puts far more energy into each pair than the model can describe.
- **Better structures.** [A search of 2,816 small cells](results/structure_search/README.md) with Pd, Ti, Zr, Y or deuterium alone saved less than 1 eV of the 266 eV a pair needs. No metal did better than deuterium alone. Each cell held at most one metal atom. The search used coarse settings, and [a finer check of 109 cells](results/structure_search/README.md#did-the-coarse-mesh-hide-a-better-cell) at 200 GPa kept that order.
- **Hot D–T plasma.** A clean, well confined plasma can reach a gain of 1 [after paying for its hot electrons](docs/hot_dt.md). The metal in these crystals rules them out as that fuel, even with unlimited confinement.
- **Closer pairs.** Deuterons would have to sit [about 0.07 to 0.08 Å apart](docs/required.md) to give 1 W/cm³ with no drive. The closest hydride pair we found is 1.56 Å apart at normal pressure and 1.11 Å at 100 GPa.
- **Other hydrides.** We ranked [20 more published hydrides](docs/hydrides.md). At its most favorable settings, the best is still 52 orders of magnitude short of one watt per cm³.
- **Machine-guided search.** The Makoto Learn tool proposed settings and `cf` scored them. For [driven pairs](docs/learned.md) the best gain was 10⁻⁶⁹. For [hot D–T plasma](docs/plasma_search.md) it reached a gain of 1, but did no better than random steps.
- **Collapsing bubbles.** Microwaves can make bubbles in heavy water that collapse violently. As a rough estimate, [a simulated 1 mm bubble](docs/cavitation.md) fuses one pair in about 500 billion collapses. Even a perfect 1 cm bubble at normal pressure would return at most 3.6% of its energy, and only with tritium.
- **Sound through the whole metal.** The strongest resonance hard palladium can carry brings its deuterons [from 2.89 to 2.87 Å](docs/sound.md). With the other atoms held still, squeezing the crystal slows fusion, and the best energy return is about 10⁻⁸⁷.

![Gain of ten routes on a logarithmic scale, with break-even marked](results/breakeven/gap.png)

## How accurate are the numbers?

The 1% tests measure numerical stability. They say nothing about errors shared by every run, and several of those are much larger than 1%.

| Source of error | What we know |
| --- | --- |
| Momentum grid | Largest rate change on the last step, 4³ to 6³: 0.3–5.2% in the three TiD₁.₅ orders, 5.0–14% in TiD₂, ZrD₂ and ZrD₁.₅, 37–40% in YD₂. Rates changed by factors of 2.1–2.2 in PdD₀.₇₅ and up to 6.2 in PdD. |
| Hydrogen pseudopotential | An [isolated D₂ comparison](docs/hydrogen_check.md) puts the pseudopotential 0.785 eV too high at 0.20 Å. Applying that shift multiplies each crystal's best gain by [2.0–2.1](results/refined/pseudopotential.csv). The published gains leave it out. |
| Nuclear forces | The model gives S(0) = 56.4 keV b for protons and 61.9 keV b for neutrons, with no D–D reaction data in the fit. The [Bosch–Hale fit](docs/beam.md#nuclear-reactions) to measurements gives 55.6 and 53.7. |
| Nuclear basis and matching radius | Below 1% in every channel. |
| Rigid lattice and a single moving coordinate | Not quantified. |

**The spin-zero neutron spread was 0.975832% in the updated 23-solution scan.** Advancing the deuteron and compact basis windows replaced three coarse cases with three larger ones. The full historical range remains 1.124944%. The same 40–44 fm radius tests are included.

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

The electronic potential, nuclear partial waves and coupling to the drive all limit a physical prediction. The original search and the first screening study used a harmonic restoring force and a screened Coulomb core with matched curvature. Later studies use constrained electronic free energies instead, and the current one joins two sets of them at 0.20 Å. The nuclear calculation uses the resulting crystal potential outside its reaction surface. In the original scan the screening length was a trial input. Changing it from 0.20 to 0.60 Å shifted the best result by about **40 orders of magnitude**. Numerical refinement of that scan's leading case changed the gain by about 0.013%. The precision of the numerical method does not imply comparable accuracy for a real material.

A [periodic electronic-structure check](docs/frozen.md#pilot-result-and-sensitivity-of-the-pair-model) on cubic TiD₂ gave 104.65 meV for one optical mode. Using this in place of 100.45 meV reduced that case’s gain in the original pair model by a factor of about 50. The pilot used a coarse electronic grid. It tests a local vibrational scale, leaving the tunneling potential uncalibrated.

The rate calculation follows one relative coordinate at a time, with the rest of the lattice held rigid. It allows interference between vibrational levels within a given product channel and retains the relative phases at the reaction surface. Different lattice sites contribute separate probabilities. The three-dimensional wave calculation checks geometric compatibility independently. It does not establish which patterns are resonant, stable or experimentally excitable. Lattice relaxation, collective quantum dynamics, defect chemistry, convergence tests of the electronic basis and crystal momentum grids and measured decoherence rates would be needed for a material-specific prediction.

## Earlier studies

Each stage changed the nuclear model, the electronic potential or the grids, so these gains are not directly comparable. All are far below 1. The [project history](docs/history.md) keeps the full account of each stage.

| Study, newest first | Highest gain on its finest grids | Report | Method |
| --- | ---: | --- | --- |
| Six channels and matching radius | 7.29 × 10⁻¹⁰¹ | [Results](results/plateau/README.md) | [Notes](docs/plateau.md) |
| Direct interior integrals | 9.05 × 10⁻¹⁰¹ | [Results](results/interior/README.md) | [Notes](docs/interior.md) |
| Two-sided projection | 1.10 × 10⁻¹⁰⁰ | [Results](results/restricted/README.md) | [Notes](docs/restricted.md) |
| Larger internal bases | 7.94 × 10⁻¹⁰¹ | [Results](results/paired/README.md) | [Notes](docs/paired.md) |
| Higher-precision integrals | 7.90 × 10⁻¹⁰¹ | [Results](results/integrals/README.md) | [Notes](docs/integrals.md) |
| Virtual breakup | 8.12 × 10⁻¹⁰¹ | [Results](results/continuum/README.md) | [Notes](docs/expanded.md) |
| Bound clusters with S and D waves | 6.60 × 10⁻¹⁰¹ | [Results](results/resolved/README.md) | [Notes](docs/spinors.md) |
| Coupled projected clusters | 4.39 × 10⁻⁹⁹ | [Results](results/coupled/README.md) | [Notes](docs/coupled.md) |
| First-order tensor transfer | 4.86 × 10⁻¹⁰¹ | [Results](results/tensor/README.md) | [Notes](docs/tensor.md) |
| Spin-singlet rearrangement | 7.26 × 10⁻¹⁰² | [Results](results/nuclear/README.md) | [Notes](docs/four_body.md) |
| Potential below 0.20 Å | 1.35 × 10⁻¹⁰⁰ | [Results](results/inner/README.md) | [Notes](docs/inner_dft.md) |
| Electronic energies down to 0.20 Å | 7.86 × 10⁻¹⁰¹ | [Results](results/nonlinear/README.md) | [Notes](docs/nonlinear.md) |
| Crystal-specific screening | 8.3 × 10⁻¹⁰² | [Results](results/screened/README.md) | [Notes](docs/electronic.md) |
| Trial screening lengths | 1.1 × 10⁻⁷⁹ | [Summary](results/reference/summary.json) | [Notes](docs/validation.md) |

[Apache License 2.0](LICENSE)
