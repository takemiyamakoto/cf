# Lattice vibrations and electron density for the 3D viewer

These files supply the atomic vibrations, the width of the pair clouds and the electron shells in the [3D viewer](../../docs/viewer.md). **They do not enter any fusion rate or energy return in this repository.**

| File | Contents |
|---|---|
| `pw.zip` | Input, log and XML result for each of the 174 Quantum ESPRESSO calculations, as `crystal_strain/label/` |
| `density.npz` | Valence electron density of each crystal on a 32³ grid over the conventional cell, in electrons per Å³ |

## Method

The archive covers 10 crystals at strains of −2%, 0 and +2%. Each one has a calculation at rest and the smallest set of single-atom displacements that crystal symmetry allows. The settings are PBE, 56/580 Ry cutoffs, a shifted 4³ momentum mesh and 0.2 eV smearing. The pseudopotentials are the ones named in [`cf.qe`](../../src/cf/qe.py).

A label gives the atom number and the direction, so `04-0` moves atom 4 along the first axis. The step is √3 times the spread expected at 300 K. At that size, the force gives an average spring constant over the quantum cloud instead of the curvature at its center. In the palladium crystals, two more steps measure how the well around deuterium changes with distance: `s` is a 0.22 Å step and `e` is a 0.32 Å diagonal step.

[`cf.viewer.lattice`](../../src/cf/viewer/lattice.py) turns the forces into spring constants, vibrations and spreads. It checks every archived input before it uses the result.

All 174 calculations converged. None reported an invalid operation, a division by zero or an overflow. Eleven reported underflow, which means that a tiny number was rounded to zero.

## Results at 300 K

The spread is the standard deviation along one axis. The lowest vibration is the lowest energy on the sampled mesh. A positive value means that the calculation finds the crystal stable.

Each cell lists strains of −2%, 0 and +2%.

| Crystal | Metal spread (Å) | Deuterium spread (Å) | Lowest vibration (meV) |
|---|---:|---:|---:|
| PdD | 0.065 / 0.072 / 0.082 | 0.157 / 0.172 / 0.191 | 2.9 / 2.5 / 2.3 |
| PdD₀.₇₅ | 0.063 / 0.071 / 0.080 | 0.156 / 0.172 / 0.190 | 3.0 / 2.6 / 2.3 |
| TiD₂, cubic | 0.066 / 0.071 / 0.075 | 0.107 / 0.111 / 0.115 | 4.1 / 3.9 / 3.7 |
| TiD₂, tetragonal | 0.069 / 0.073 / 0.078 | 0.109 / 0.113 / 0.117 | 3.6 / 3.4 / 3.2 |
| ZrD₂ | 0.065 / 0.069 / 0.075 | 0.111 / 0.115 / 0.120 | 2.7 / 2.5 / 2.3 |
| ZrD₁.₅ | 0.068 / 0.073 / 0.079 | 0.110 / 0.114 / 0.119 | 2.9 / 2.7 / 2.6 |
| YD₂ | 0.069 / 0.074 / 0.079 | 0.118 / 0.123 / 0.128 | 2.9 / 2.8 / 2.6 |
| TiD₁.₅, edge vacancies | 0.077 / 0.083 / 0.089 | 0.114 / 0.118 / 0.123 | 3.3 / 3.1 / 3.0 |
| TiD₁.₅, face vacancies | 0.077 / 0.082 / 0.088 | 0.114 / 0.118 / 0.123 | 3.3 / 3.1 / 3.0 |
| TiD₁.₅, body vacancies | 0.075 / 0.080 / 0.086 | 0.111 / 0.115 / 0.120 | 3.6 / 3.4 / 3.2 |

## Agreement with the pair model

The [pair model](../refined/README.md) uses a separate set of calculations that move both deuterons at once. The energy of the pair vibration can be compared directly.

**Titanium, zirconium and yttrium.** The two calculations agree within 0.8% on all 33 paths.

**Palladium.** They disagree on all six paths.

| Path | Pair model (meV) | These springs (meV) | Pair model spread (Å) | These springs (Å) |
|---|---:|---:|---:|---:|
| PdD, −2% | 45.6 | 60.9 | 0.25 | 0.20 |
| PdD, 0 | 35.2 | 53.9 | 0.30 | 0.22 |
| PdD, +2% | 24.3 | 47.8 | 0.38 | 0.24 |
| PdD₀.₇₅, −2% | 50.5 | 64.8 | 0.23 | 0.19 |
| PdD₀.₇₅, 0 | 40.5 | 58.0 | 0.27 | 0.21 |
| PdD₀.₇₅, +2% | 30.1 | 52.0 | 0.33 | 0.23 |

The spread here is that of the distance between the two deuterons. The well around deuterium in palladium is soft toward the neighboring deuterium and stiff toward the metal. The pair model moves only along the soft line and holds the sideways motion still. A real deuteron moves sideways as well and meets the stiffer parts of the well, which raises its average spring constant. The momentum meshes also differ: 6³ in the pair model and 4³ here. The viewer uses the pair model for the separation and this calculation for all other motion.

In PdD₀.₇₅ at +2% strain the well is so shallow that a cloud narrower than about 0.12 Å would not be held at all. The crystal is stable at its own spread of 0.190 Å.

## Limits

- One conventional cell gives only the sum of the springs to repeated copies of an atom. The code shares that sum among the nearest copies, so vibrations with short wavelengths are approximate.
- The 4³ momentum mesh is not converged. The [grid study](../refined/README.md) shows the effect on the pair model.
- Vibrations are independent of each other. The electric field of polar vibrations is left out.
- Atoms stay at the ideal positions of the pair model. Next to a missing atom they still feel a force of up to 0.6 eV/Å. The vibrations use only changes in force, so this residual is subtracted.
- Lattice constants are fixed. Thermal expansion is left out.
