"""Reproducible spin-degenerate periodic Kohn–Sham calculations using pw.x."""

from __future__ import annotations

import hashlib
import math
import os
import shutil
import subprocess
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import spglib
from ase import Atoms
from scipy.constants import physical_constants

from .crystals import Crystal
from .study import Plan, save_json, structure_set

RY_EV = physical_constants["Rydberg constant times hc in eV"][0]
PP_BASE = "https://pseudopotentials.quantum-espresso.org/upf_files/"
DIGESTS = {
    "H": "e03cd098d78e3eeb37cc9f790690f5827234cbc019fb621913391689a9ddacf7",
    "Pd": "688fa9d3af3f888e2ce459951f876919f9471af1428c9ecff0f86438d2c50821",
    "Ti": "1f721f8a2a3b14bf0dd089d9b3e0a6db8cd3b1bb8c1b64c032456edf06826890",
    "Zr": "afe29928660f24bdb79100e5a06c567e7e8f257f87f75dfde8e76c48b26cc66a",
    "Y": "143c3bbde3ae4d8d5988df30391c79515eb9b7560791812b6dcb2f432e427173",
}
ELECTRONS = {"H": 1, "Pd": 18, "Ti": 12, "Zr": 12, "Y": 11}


def upf(sym):
    return sym + ".pbe-" + ("" if sym == "H" else "spn-") + "rrkjus_psl.1.0.0.UPF"


def potentials(folder, *, download=False):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    for symbol, expected in DIGESTS.items():
        path = folder / upf(symbol)
        if not path.exists() and download:
            with urlopen(PP_BASE + path.name, timeout=90) as stream:
                data = stream.read()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"Unexpected content for {symbol}")
            path.write_bytes(data)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Invalid pseudopotential {path}")


def primitive(c: Crystal) -> Atoms:
    a = c.atoms
    axes, frac, z = spglib.find_primitive(
        (a.cell.array, a.get_scaled_positions(), a.numbers), symprec=1.0e-6
    )
    b = Atoms(numbers=z, cell=axes, scaled_positions=frac, pbc=True)
    if not math.isclose(a.get_volume() / len(a), b.get_volume() / len(b), rel_tol=1.0e-7):
        raise ArithmeticError("primitive reduction changed the atomic density")
    return b


def name(crystal, strain):
    return f"{crystal.name}_{strain:+.4f}"


def input_text(a, mesh=4, sigma_ev=0.2, cutoff_ry=56, density_ry=580, *, offset=0, forces=False):
    if not 1 <= mesh <= 80 or not 0.002 <= sigma_ev <= 1 or not 1 < cutoff_ry <= density_ry:
        raise ValueError("invalid pw.x settings")
    if offset not in (0, 1):
        raise ValueError("expected a zero or half-step k shift")
    symbols = a.get_chemical_symbols()
    species = sorted(set(symbols))
    nel = sum(ELECTRONS[s] for s in symbols)
    nb = math.ceil(nel / 2) + max(6, math.ceil(nel * 0.12))

    def vector(r):
        return " ".join(f"{x:.14f}" for x in r)

    text = f"""&control
 calculation='scf', prefix='cf', outdir='./', pseudo_dir='./pseudo',
 {"tprnfor=.true., " if forces else ""}disk_io='low', verbosity='low'
/
&system
 ibrav=0, nat={len(a)}, ntyp={len(species)}, nspin=1, nbnd={nb},
 ecutwfc={cutoff_ry}, ecutrho={density_ry}, occupations='smearing',
 smearing='fd', degauss={sigma_ev / RY_EV:.13f}
/
&electrons
 conv_thr=1.d-7, mixing_beta=0.45, electron_maxstep=100
/
ATOMIC_SPECIES
"""
    for sym in species:
        mass = 2.01410177812 if sym == "H" else a.get_masses()[symbols.index(sym)]
        text += f"{sym} {mass} {upf(sym)}\n"
    text += (
        "CELL_PARAMETERS angstrom\n"
        + "\n".join(map(vector, a.cell.array))
        + "\nATOMIC_POSITIONS crystal\n"
    )
    text += "".join(f"{s} {vector(r)}\n" for s, r in zip(symbols, a.get_scaled_positions()))
    return text + f"K_POINTS automatic\n{mesh} {mesh} {mesh} {offset} {offset} {offset}\n"


def prepare(
    out, pp, *, k_small=6, k_large=4, sigma_ev=0.2, cutoff_ry=56, density_ry=580, selection=None
):
    potentials(pp)
    tasks = []
    for c in structure_set(Plan()):
        for strain in (0.0, -0.02, 0.02):
            if selection is not None and (c.name, strain) not in selection:
                continue
            atoms = primitive(c.strained(strain))
            k = k_small if len(atoms) <= 3 else k_large
            text = input_text(atoms, k, sigma_ev, cutoff_ry, density_ry)
            folder = Path(out) / name(c, strain)
            folder.mkdir(parents=True, exist_ok=True)
            for s in set(atoms.get_chemical_symbols()):
                target = folder / "pseudo" / upf(s)
                target.parent.mkdir(exist_ok=True)
                if not target.exists():
                    shutil.copyfile(Path(pp) / upf(s), target)
                if hashlib.sha256(target.read_bytes()).hexdigest() != DIGESTS[s]:
                    raise ValueError("UPF mismatch")
            path = folder / "pw.in"
            if path.exists() and path.read_text() != text:
                raise ValueError("use a new directory for different inputs")
            path.write_text(text)
            tasks.append(folder)
    return tasks


def run_one(folder, exe):
    folder = Path(folder)
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    with (folder / "pw.log").open("w") as log:
        subprocess.run(
            [str(Path(exe).absolute()), "-in", "pw.in"],
            cwd=folder,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    if "JOB DONE." not in (folder / "pw.log").read_text():
        raise RuntimeError(f"pw.x did not finish in {folder}")


PP_TEXT = """&INPUTPP
 prefix='cf',
 outdir='./',
 filplot='ldos.dat',
 plot_num=3,
/
&PLOT
 nfile=1,
 filepp(1)='ldos.dat',
 iflag=3,
 output_format=6,
 fileout='ldos.cube'
/
"""


def postprocess(folder, exe):
    folder = Path(folder)
    (folder / "pp.in").write_text(PP_TEXT)
    env = {
        **os.environ,
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
    }
    with (folder / "pp.log").open("w") as log:
        subprocess.run(
            [str(Path(exe).absolute()), "-in", "pp.in"],
            cwd=folder,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    if "JOB DONE." not in (folder / "pp.log").read_text():
        raise RuntimeError(f"pp.x did not finish in {folder}")


HA_EV = physical_constants["Hartree energy in eV"][0]
BOHR_A = physical_constants["Bohr radius"][0] * 1e10


def _vec(text):
    return list(map(float, text.split()))


def parse_xml(path, *, offset=0):
    """Read a spin-degenerate QE XML output in Hartree atomic units."""
    from xml.etree.ElementTree import parse

    root = parse(path).getroot()
    result = root.find("output")
    if (
        root.findtext("exit_status") != "0"
        or result is None
        or result.findtext("convergence_info/scf_conv/convergence_achieved") != "true"
    ):
        raise ValueError("incomplete or unconverged electronic calculation")
    b = result.find("band_structure")
    if (
        b.findtext("lsda") != "false"
        or b.findtext("noncolin") != "false"
        or b.findtext("smearing") != "fd"
        or result.findtext("dft/functional") != "PBE"
    ):
        raise ValueError("expected a nonmagnetic PBE Fermi–Dirac calculation")
    a = result.find("atomic_structure")
    cell = np.array([_vec(v.text) for v in a.find("cell")]) * BOHR_A
    atoms = a.findall("atomic_positions/atom")
    samples = b.findall("ks_energies")
    mesh = b.find("starting_k_points/monkhorst_pack")
    if any(int(mesh.get("k" + str(i))) != offset for i in (1, 2, 3)):
        raise ValueError(
            "expected a Gamma-centred mesh" if offset == 0 else "expected a half-shifted mesh"
        )
    bands = np.array([_vec(k.findtext("eigenvalues")) for k in samples]) * HA_EV
    if bands.shape != (int(b.findtext("nks")), int(b.findtext("nbnd"))):
        raise ValueError("incomplete band table")
    return dict(
        qe_version=root.find("general_info/creator").get("VERSION"),
        cell_a=cell.tolist(),
        symbols=[atom.get("name") for atom in atoms],
        positions_a=(np.array([_vec(atom.text) for atom in atoms]) * BOHR_A).tolist(),
        electrons=float(b.findtext("nelec")),
        fermi_ev=float(b.findtext("fermi_energy")) * HA_EV,
        sigma_ev=float(b.find("smearing").get("degauss")) * HA_EV,
        scf_steps=int(result.findtext("convergence_info/scf_conv/n_scf_steps")),
        scf_error_ha=float(result.findtext("convergence_info/scf_conv/scf_error")),
        total_energy_ha=float(result.findtext("total_energy/etot")),
        cutoff_ry=float(result.findtext("basis_set/ecutwfc")) * 2,
        density_ry=float(result.findtext("basis_set/ecutrho")) * 2,
        mesh=[int(mesh.get("nk" + str(i))) for i in (1, 2, 3)],
        alat_a=float(a.get("alat")) * BOHR_A,
        kpoints_2pi_alat=[_vec(k.findtext("k_point")) for k in samples],
        weights_with_spin=[float(k.find("k_point").get("weight")) for k in samples],
        bands_ev=bands.tolist(),
    )


def cube(path, cell_a):
    """Read pp.x plot 3 as states per eV per Å³. Confirm the metric and units."""
    with Path(path).open() as stream:
        next(stream)
        next(stream)
        count, *origin = _vec(next(stream))
        if count <= 0 or any(origin):
            raise ValueError("expected a scalar cube with zero origin")
        dims = np.array([_vec(next(stream)) for _ in range(3)])
        shape = dims[:, 0].astype(int)
        if not np.allclose(shape[:, None] * dims[:, 1:] * BOHR_A, cell_a, atol=4e-5):
            raise ValueError("cube axes disagree with DFT lattice")
        for _ in range(int(count)):
            next(stream)
        data = np.fromstring(stream.read(), sep=" ").reshape(tuple(shape))
    return data / (RY_EV * BOHR_A**3)


def check_geometry(data, c):
    target = primitive(c)
    if (
        target.get_chemical_symbols() != data["symbols"]
        or not np.allclose(data["cell_a"], target.cell.array, atol=1.0e-6, rtol=1.0e-6)
        or not np.allclose(data["positions_a"], target.positions, atol=1.0e-6, rtol=1.0e-6)
        or sum(ELECTRONS[s] for s in data["symbols"]) != data["electrons"]
    ):
        raise ValueError(f"unexpected cell or electron count for {c.name}")


def extract(folder, archive, c, strain):
    """Retain the self-contained DFT data needed to reproduce response and fusion."""
    folder = Path(folder)
    out = Path(archive) / name(c, strain)
    out.mkdir(exist_ok=True, parents=True)
    for fn in ("pw.log", "pp.log"):
        if "JOB DONE." not in (folder / fn).read_text():
            raise ValueError("incomplete calculation")
    data = parse_xml(folder / "cf.xml")
    check_geometry(data, c.strained(strain))
    field = cube(folder / "ldos.cube", data["cell_a"])
    for s in set(data["symbols"]):
        if hashlib.sha256((folder / "pseudo" / upf(s)).read_bytes()).hexdigest() != DIGESTS[s]:
            raise ValueError("mismatched pseudopotential")
    data.update(
        material=c.name,
        strain=strain,
        pseudopotentials={upf(s): DIGESTS[s] for s in set(data["symbols"])},
    )
    for fn in ("pw.in", "pp.in"):
        shutil.copyfile(folder / fn, out / fn)
    np.savez_compressed(out / "field.npz", ldos_ev_a3=field.astype("<f4"))
    save_json(out / "bands.json", data)


def generate(
    work, archive, pp, *, pw="pw.x", post="pp.x", jobs=1, download=False, inputs_only=False
):
    """Create or resume the 36 DFT calculations. Existing inputs must match exactly."""
    from concurrent.futures import ThreadPoolExecutor

    from .screening import datasets

    potentials(pp, download=download)
    tasks = list(datasets())
    for label, small, large in [("electronic", 6, 4), ("fine", 10, 6), ("dense", 14, 4)]:
        selection = {(c.name, s) for dataset, c, s in tasks if dataset == label}
        prepare(Path(work) / label, pp, k_small=small, k_large=large, selection=selection)
    if inputs_only:
        return {"inputs": len(tasks)}
    pw_path, post_path = shutil.which(pw), shutil.which(post)
    if not pw_path or not post_path:
        raise FileNotFoundError("supply paths to Quantum ESPRESSO pw.x and pp.x")

    def execute(task):
        label, c, strain = task
        folder = Path(work) / label / name(c, strain)

        def finished(log):
            return (folder / log).exists() and "JOB DONE." in (folder / log).read_text()

        if not (finished("pw.log") and (folder / "cf.xml").exists()):
            run_one(folder, pw_path)
            refresh = True
        else:
            refresh = False
        if refresh or not (finished("pp.log") and (folder / "ldos.cube").exists()):
            postprocess(folder, post_path)
        extract(folder, Path(archive) / label, c, strain)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(execute, tasks))
    return {"archived": len(tasks)}
