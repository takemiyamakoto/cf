# Where the electrons move as deuterons approach

At every sampled separation $r$, a periodic Kohn–Sham calculation solves for the electrons with two D nuclei constrained to the bond axis. The midpoint, cell vectors and other nuclei stay fixed. The whole crystal can respond electronically, including the metal host. The ion configuration repeats once per simulation cell. The pair therefore interacts with a periodic array of copies. This path describes an adiabatic change in the prescribed crystal geometry.

The [path solver](../src/cf/approach.py) supplies the energy and force data used to construct the pair potential. The density analysis below is an independent diagnostic. Multiplying the rate by an extra enhancement inferred from these fields would count the response twice.

## From the charge density to a deformation field

Here $n_r(\mathbf x)$ counts valence electrons per Å³, with semicore electrons included where present in the pseudopotential. The density of electrons near the midpoint can increase just because both D atoms bring their electron distributions closer. To isolate changes beyond the motion of isolated atomic densities, define

$$
d_r(\mathbf x) = n_r(\mathbf x) - \sum_s n_s^{\rm atom}(\mathbf x-\mathbf R_s(r)).
$$

The second term sums the spherical atomic reference densities in the same pseudopotentials, at the displaced sites. Positive $d_r$ means accumulation relative to this superposition. Compare with the original sites at separation $r_0$ using $\Delta n=n_r-n_{r_0}$ and $\Delta d=d_r-d_{r_0}$. The latter measures changes in the bonding and redistribution pattern. It depends on the atomic reference and includes changes throughout the cell.

The [analysis code](../src/cf/redistribution.py) reads the converged complex Fourier components in Quantum ESPRESSO's HDF5 charge restart. It checks the reciprocal basis against the cell, validates the pseudopotential files and synthesizes the density on a periodic grid. When the FFT shape varies with crystal symmetry, each axis uses the largest sample count on the path. All available Fourier components are retained. This step aligns the fields for subtraction. It cannot remove errors in the underlying electronic calculations.

For a spherical atomic density, the form factor at wave number $q$ is the radial integral of $4\pi u^2 n^{\rm atom}(u)\sin(qu)/(qu)$. The radial UPF charge already includes $4\pi u^2$. We use the [QE 7.6 radial cutoff convention](https://github.com/QEF/q-e/blob/qe-7.6/Modules/read_pseudo.f90#L174-L187), composite Simpson quadrature, a [0.01 bohr⁻¹ table with cubic interpolation](https://github.com/QEF/q-e/blob/qe-7.6/upflib/rhoat_mod.f90) and [phase factors for the actual ion positions](https://github.com/QEF/q-e/blob/qe-7.6/PW/src/atomic_rho.f90). The radial cutoff near 10 bohr leaves a small constant offset in the cell integral of $d_r$. We retain this offset in the raw data. It cancels in $\Delta d$.

## How nonlinear is the change?

The centered finite difference at $r_0 \pm h$ estimates the response to a small separation change, with $h=0.14$ Å on the published paths. The residual for a larger excursion is

$$
R_r(\mathbf x)=\Delta d(\mathbf x) -
(r-r_0) \frac{d_{r_0+h}(\mathbf x)-d_{r_0-h}(\mathbf x)}{2h}.
$$

This tests linearity **in the bond displacement**. The external potential itself changes nonlinearly as the ions move. Finite-difference and electronic-structure errors also enter the residual. A nonzero value alone tells us little about a nonlinear susceptibility to an applied electric field. A large residual can reflect a poor extrapolation of the local slope over a long path.

Each path has a `charge.json` with zero-based site indices, the reference index, the two finite-difference indices, a fixed Cartesian center and direction, FFT grids and the ordered list of points. Distances are in Å. All charge integrals count electrons. Positive changes mean more electrons.

| Field | Interpretation |
| --- | --- |
| `electrons`, `integrated_e` | Valence count in the SCF and integral of its reconstructed density |
| `deformation_offset_e` | Integral of $d_r$ over the cell |
| `moved_e` | Half the cell integral of the absolute value of $\Delta n$ |
| `redistributed_e` | Same measure for $\Delta d$ |
| `nonlinear_e` | Same measure for $R_r$ |
| `sphere_e`, `sphere_change_e` | Integral of $n_r$ and signed change in a sphere of radius 0.50 Å centered on the fixed bond midpoint |
| `sphere_redistributed_e`, `sphere_nonlinear_e` | Signed sphere integrals of $\Delta d$ and $R_r$ |

For a conserved field difference the half-integral counts accumulation once, since depletion has equal magnitude. These values describe spatial rearrangement within one cell. They cannot assign electrons to particular ions. We require the total electron count and the integral of $\Delta d$ to agree with their expected values to within $10^{-5}$ electron. To integrate the fixed sphere we apply the analytic Fourier transform of its indicator, $V_{\rm sphere} 3j_1(qR)/(qR)$, including the center phase and the continuous limit at zero wave number. This avoids a binary mask that changes abruptly near the probe boundary.

For example, in [unstrained cubic TiD₂](../results/nonlinear/paths/TiD2_+0.0000_4-5/charge.json) the midpoint sphere gains **0.309 electrons** as the pair moves from 2.22 to 1.10 Å. Moving the reference atoms accounts for 0.209 electrons. The remaining change is 0.099 electrons, compared with 0.029 from extrapolating the local slope of the deformation field. The difference of **0.070 electrons** quantifies the departure from that extrapolation in this particular probe. These independently rounded numbers describe the density in a chosen volume. They cannot be interpreted as a multiplier on the fusion rate.

The smaller separations probe overlapping pseudopotential regions. The density there is a pseudocharge and is sensitive to the representation of short distances. These calculations do not resolve electronic structure at nuclear contact.

## Inspect the archived fields

Each `profiles.npz` contains a line cut along the bond axis at 161 positions from −2 to +2 Å relative to the midpoint. We unwrap each ion relative to its original site before determining separation and use periodic cubic interpolation to evaluate both fields. This preserves the chosen orientation across unit-cell boundaries. The D sites lie at $x=\pm r/2$. The following example uses the [unstrained PdD₀.₇₅ path](../results/nonlinear/paths/PdD075_+0.0000_4-5).

```python
import json
from pathlib import Path

import numpy as np

path = Path("results/nonlinear/paths/PdD075_+0.0000_4-5")
report = json.loads((path / "charge.json").read_text())
ref = report["reference"]
lo, hi = report["derivative_indices"]
with np.load(path / "profiles.npz", allow_pickle=False) as arrays:
    x, r = arrays["x_a"], arrays["distance_a"]
    n, d = arrays["density_e_a3"], arrays["deformation_e_a3"]
    j = np.argmin(r)
    slope = (d[hi] - d[lo]) / (r[hi] - r[lo])
    residual = d[j] - d[ref] - (r[j] - r[ref]) * slope
    mid = np.argmin(abs(x))
    print(r[j], n[j, mid] - n[ref, mid], d[j, mid] - d[ref, mid], residual[mid])
```

The three-dimensional integrals use the full FFT grids. The compact line profiles suffice to recompute the one-dimensional residual. To recompute volumetric quantities, regenerate the charge restarts with the archived inputs.

## Independent field checks

The [comparison data](../results/nonlinear/charge_check.json) report maximum absolute and root-mean-square errors over **all FFT nodes** against the two native [Quantum ESPRESSO pp.x fields](https://www.quantum-espresso.org/Doc/INPUT_PP.html), number 0 for $n_r$ and number 9 for $d_r$. These comparisons test the reconstruction from the same converged calculation. They do not measure physical accuracy or convergence with the number of k points. The extra YD₂ comparison uses an unshifted $2^3$ mesh. The other comparison cases use the half-shifted $2^3$ mesh. All offsets apply on the three axes.

For the 18 comparisons, including PdD₀.₇₅ and TiD₂ at 0.20 Å, the total sample count was 5,702,715 nodes per field. Maximum absolute differences were below $3.4\times 10^{-9}$ electrons/Å³ for the electron density and $3.4\times 10^{-10}$ electrons/Å³ for the deformation field.

To repeat just the checked cases, install the project's `dft` extras, put Quantum ESPRESSO 7.6 with HDF5 support on the path and run this example from the repository root. Use a fresh directory for the generated calculations. The intermediate `pp.x` files contain the three-dimensional fields in its formatted `filplot` precision.

```python
import json
import shutil
from pathlib import Path

from cf import approach, qe, redistribution

root = Path("run/charge-verification")
pp = root / "pseudo"
qe.potentials(pp, download=True)
paths = {name: (c, bond) for name, c, strain, bond, count in approach.paths()}
checks = json.loads(Path("results/nonlinear/charge_check.json").read_text())
for case in checks:
    c, bond = paths[case["path"]]
    step = case["point"]
    r = approach.radii(c.atoms.get_distance(*bond))[step]
    atoms = approach.move(c, bond, r)
    folder = root / case["path"] / f"{step:02d}"
    folder.mkdir(parents=True)
    (folder / "pseudo").symlink_to(pp.resolve(), target_is_directory=True)
    deck = qe.input_text(atoms, mesh=2, offset=case["offset"], forces=True)
    (folder / "pw.in").write_text(deck)
    qe.run_one(folder, shutil.which("pw.x"))
    redistribution.postprocess(folder, "pp.x")
    errors = redistribution.compare(folder)
    print(case["path"], step, errors)
    assert max(errors[key] for key in ("density_max_e_a3", "deformation_max_e_a3")) < 1e-8
```
