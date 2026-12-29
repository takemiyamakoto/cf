"""Compare PBE electronic energies for isolated H2 in two representations."""

from __future__ import annotations

import hashlib
import json
import math
import shutil
from pathlib import Path
from xml.etree import ElementTree

import numpy as np

from . import qe
from .study import save_json

RADII_A = (0.10, 0.15, 0.20, 0.25, 0.35, 0.40, 0.50, 0.60, 0.75, 0.85, 1.10, 1.50)


def pw_input(r_a, *, side=9.0, cutoff=56):
    """Neutral closed-shell H2 in a cube with isolated electrostatics."""
    middle = side / 2
    return f"""&CONTROL
 calculation='scf', prefix='h2', outdir='./', pseudo_dir='./pseudo',
 disk_io='nowf', verbosity='low', tprnfor=.true.
/
&SYSTEM
 ibrav=1, A={side}, nat=2, ntyp=1, nspin=1,
 ecutwfc={cutoff}, ecutrho=580, occupations='fixed', assume_isolated='mt'
/
&ELECTRONS
 conv_thr=1.d-10, mixing_beta=0.5, electron_maxstep=120
/
ATOMIC_SPECIES
H 2.01410177812 {qe.upf("H")}
ATOMIC_POSITIONS angstrom
H {middle:.6f} {middle:.6f} {middle - r_a / 2:.6f}
H {middle:.6f} {middle:.6f} {middle + r_a / 2:.6f}
K_POINTS gamma
"""


def run_pw(work, pseudo, pw, r_a, *, side=9.0, cutoff=56):
    folder = Path(work) / f"pw_{side:.1f}_{cutoff}_{r_a:.2f}"
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "pseudo" / qe.upf("H")
    target.parent.mkdir(exist_ok=True)
    if not target.exists():
        shutil.copyfile(Path(pseudo) / target.name, target)
    if hashlib.sha256(target.read_bytes()).hexdigest() != qe.DIGESTS["H"]:
        raise ValueError("wrong H pseudopotential")
    name = folder / "pw.in"
    text = pw_input(r_a, side=side, cutoff=cutoff)
    if name.exists() and name.read_text() != text:
        raise ValueError("mismatched H2 calculation, use a fresh work directory")
    name.write_text(text)
    xml, log = folder / "h2.save" / "data-file-schema.xml", folder / "pw.log"
    if not (xml.exists() and log.exists() and "JOB DONE." in log.read_text()):
        qe.run_one(folder, pw)
    return read_pw(xml, r_a, side, cutoff)


def read_pw(xml, r_a, side, cutoff):
    root = ElementTree.parse(xml).getroot()
    data = root.find("output")
    if (
        root.findtext("exit_status") != "0"
        or data is None
        or data.findtext("convergence_info/scf_conv/convergence_achieved") != "true"
        or data.findtext("dft/functional") != "PBE"
        or data.findtext(".//assume_isolated") != "martyna_tuckerman"
        or data.findtext("band_structure/lsda") != "false"
        or data.findtext("band_structure/occupations_kind") != "fixed"
        or float(data.findtext("band_structure/nelec")) != 2
        or int(data.findtext("band_structure/nks")) != 1
        or float(data.findtext("basis_set/ecutwfc")) * 2 != cutoff
        or float(data.findtext("basis_set/ecutrho")) * 2 != 580
    ):
        raise ValueError("unexpected or unconverged H2 calculation")
    atoms = data.findall("atomic_structure/atomic_positions/atom")
    positions = np.array([list(map(float, a.text.split())) for a in atoms]) * qe.BOHR_A
    if [a.get("name") for a in atoms] != ["H", "H"] or not np.allclose(
        positions - side / 2, [[0, 0, -r_a / 2], [0, 0, r_a / 2]], rtol=1e-6, atol=2e-7
    ):
        raise ValueError("wrong H2 geometry")
    cell = (
        np.array([list(map(float, v.text.split())) for v in data.find("atomic_structure/cell")])
        * qe.BOHR_A
    )
    nuclear = float(data.findtext("total_energy/ewald"))
    total = float(data.findtext("total_energy/etot"))
    error = float(data.findtext("convergence_info/scf_conv/scf_error"))
    if (
        not np.allclose(cell, side * np.eye(3), rtol=1e-7)
        or not math.isclose(nuclear, qe.BOHR_A / r_a, rel_tol=1e-7)
        or not math.isfinite(total)
        or not 0 <= error < 5e-11
    ):
        raise ValueError("inconsistent isolated cell, nuclear term or SCF result")
    return dict(
        cube_side_a=side,
        cutoff_ry=cutoff,
        density_ry=580,
        nuclear_ha=nuclear,
        qe_version=root.find("general_info/creator").get("VERSION"),
        scf_error_ha=error,
        steps=int(data.findtext("convergence_info/scf_conv/n_scf_steps")),
        energy_ha=total,
    )


def all_electron(r_a, *, basis="unc-cc-pv5z", grid=5):
    """Compute spin-restricted all-electron PBE, including the two proton repulsion."""
    import pyscf
    from pyscf import dft, gto, lib

    # Tight primitives improve the description of the H cusps at short distance.
    functions = gto.format_basis({"H": basis})["H"]
    largest = max(p[0] for shell in functions if shell[0] == 0 for p in shell[1:])
    functions.extend([[0, [largest * factor, 1.0]] for factor in (4, 16, 64)])
    mol = gto.M(
        atom=[("H", (0, 0, -r_a / 2)), ("H", (0, 0, r_a / 2))],
        unit="Angstrom",
        basis={"H": functions},
        spin=0,
        verbose=0,
    )
    eigmin = float(np.linalg.eigvalsh(mol.intor("int1e_ovlp"))[0])
    if eigmin < 1e-9:
        raise ValueError("ill-conditioned H2 basis")
    mf = dft.RKS(mol, xc="PBE")
    mf.grids.level = grid
    mf.conv_tol = 1e-11
    mf.chkfile = None
    with lib.with_omp_threads(1 if lib.num_threads() > 1 else None):
        energy = mf.kernel()
    if not mf.converged or not math.isfinite(energy):
        raise ArithmeticError("unconverged H2 calculation")
    return dict(
        pyscf_version=pyscf.__version__,
        libxc_version=dft.libxc.__version__,
        basis=basis,
        added_s_exponents=[largest * factor for factor in (4, 16, 64)],
        grid_level=grid,
        basis_size=mol.nao_nr(),
        min_overlap_eigenvalue=eigmin,
        steps=mf.cycles,
        energy_ha=float(energy),
    )


def offsets(samples):
    """Relative energy (eV) from the longest separation, then all minus pseudo."""
    ae = np.array([row["all_electron"]["energy_ha"] for row in samples])
    pp = np.array([row["plane_wave"]["energy_ha"] for row in samples])
    if not np.isfinite(ae).all() or not np.isfinite(pp).all():
        raise ValueError("nonfinite hydrogen energies")
    return ((ae - ae[-1]) - (pp - pp[-1])) * qe.HA_EV


def generate(work, archive, pseudo, pw):
    """Run fixed-geometry reference calculations. Existing matched QE runs may be reused."""
    rows = []
    for r in RADII_A:
        pp = run_pw(work, pseudo, pw, r)
        ae = all_electron(r)
        rows.append(dict(r_a=r, plane_wave=pp, all_electron=ae))
    for row, delta in zip(rows, offsets(rows), strict=True):
        row["delta_ev"] = float(delta)
    data = dict(
        cube_side_a=9.0,
        cutoff_ry=56,
        density_ry=580,
        hydrogen_upf=qe.upf("H"),
        hydrogen_sha256=qe.DIGESTS["H"],
        reference_a=RADII_A[-1],
        samples=rows,
    )
    out = Path(archive)
    out.mkdir(exist_ok=True, parents=True)
    save_json(out / "check.json", data)
    return data


class _Shift:
    """C¹ shape-preserving Hermite curve, constant outside the tabulated span."""

    def __init__(self, r, shift):
        from scipy.interpolate import CubicHermiteSpline, PchipInterpolator

        slopes = PchipInterpolator(r, shift).derivative()(r)
        slopes[0] = slopes[-1] = 0
        self.curve = CubicHermiteSpline(r, shift, slopes, extrapolate=False)
        self.left = float(shift[0])

    def __call__(self, r_a, nu=0):
        """nu=0 gives eV and nu=1 gives eV per Å."""
        x = np.asarray(r_a, dtype=float)
        if nu not in (0, 1) or not np.isfinite(x).all() or np.any(x < 0):
            raise ValueError("expected nonnegative separations and derivative order 0 or 1")
        value = np.where(
            x <= RADII_A[0],
            self.left if nu == 0 else 0.0,
            np.where(x >= RADII_A[-1], 0.0, self.curve(x, nu)),
        )
        return float(value) if value.ndim == 0 else value


def correction(folder):
    """Load a molecular sensitivity term to ADD to a periodic pseudo-based potential."""
    data = json.loads((Path(folder) / "check.json").read_text())
    rows = data["samples"]
    if (
        data["hydrogen_sha256"] != qe.DIGESTS["H"]
        or data["hydrogen_upf"] != qe.upf("H")
        or data["reference_a"] != RADII_A[-1]
        or (data["cube_side_a"], data["cutoff_ry"], data["density_ry"]) != (9.0, 56, 580)
        or tuple(row["r_a"] for row in rows) != RADII_A
    ):
        raise ValueError("unexpected H2 reference data")
    for row in rows:
        pp, ae = row["plane_wave"], row["all_electron"]
        if (
            (pp["cube_side_a"], pp["cutoff_ry"], pp["density_ry"]) != (9.0, 56, 580)
            or not 0 <= pp["scf_error_ha"] < 5e-11
            or not math.isclose(pp["nuclear_ha"], qe.BOHR_A / row["r_a"], rel_tol=1e-7)
            or ae["basis"] != "unc-cc-pv5z"
            or ae["grid_level"] != 5
            or ae["basis_size"] != 122
        ):
            raise ValueError("inconsistent molecular calculation settings")
    shift = offsets(rows)
    if not np.allclose(shift, [row["delta_ev"] for row in rows], atol=1e-9, rtol=1e-9):
        raise ValueError("inconsistent H2 energy offsets")
    return _Shift(RADII_A, shift)


def convergence(work, archive, pseudo, pw):
    """Repeat short distances and the common reference, changing one setting per check."""
    samples = json.loads((Path(archive) / "check.json").read_text())["samples"]
    entries = []
    for row in samples:
        r = row["r_a"]
        if r not in (0.10, 0.20, 1.50):
            continue
        entries.append(
            dict(
                r_a=r,
                smaller_basis=all_electron(r, basis="unc-cc-pvqz"),
                finer_grid=all_electron(r, grid=6),
                higher_cutoff=run_pw(work, pseudo, pw, r, cutoff=84),
                larger_box=run_pw(work, pseudo, pw, r, side=10.5),
            )
        )
    save_json(Path(archive) / "convergence.json", entries)


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--pseudo", required=True, type=Path)
    parser.add_argument("--pw", default="pw.x")
    parser.add_argument("--convergence", action="store_true")
    args = parser.parse_args()
    pw = shutil.which(args.pw)
    if not pw:
        parser.error("supply a Quantum ESPRESSO pw.x executable")
    generate(args.work, args.out, args.pseudo, pw)
    if args.convergence:
        convergence(args.work, args.out, args.pseudo, pw)


if __name__ == "__main__":
    main()
