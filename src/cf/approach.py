"""Fixed-cell, constrained nearest-pair paths for periodic PBE calculations."""

import hashlib
import math
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree.ElementTree import parse
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np

from . import qe
from .crystals import shells
from .study import save_json


def radii(distance):
    """Separation in Å, ordered from the equilibrium point through compression."""
    n = math.ceil((distance - 0.36 - 1.50) / 0.38)
    return [
        distance,
        distance - 0.14,
        *np.linspace(distance - 0.36, 1.50, n + 1),
        1.10,
        0.85,
        0.60,
        0.40,
        0.20,
        distance + 0.14,
        distance + 0.36,
    ]


def move(c, pair, r):
    if (
        not math.isfinite(r)
        or r <= 0
        or pair[0] == pair[1]
        or any(c.atoms.numbers[k] != 1 for k in pair)
    ):
        raise ValueError("Two different D sites and positive separation required")
    a = c.atoms.copy()
    i, j = pair
    v = a.positions[j] - a.positions[i]
    d = float(np.linalg.norm(v))
    delta = 0.5 * (1 - r / d) * v
    a.positions[i] += delta
    a.positions[j] -= delta
    return a


def prepare(c, pair, mesh, root, pp):
    d = c.atoms.get_distance(*pair)
    folders = []
    for k, r in enumerate(radii(d)):
        folder = Path(root) / f"{k:02d}"
        folder.mkdir(parents=True, exist_ok=True)
        if not (folder / "pseudo").exists():
            (folder / "pseudo").symlink_to(Path(pp).resolve(), target_is_directory=True)
        if (folder / "pseudo").resolve() != Path(pp).resolve():
            raise ValueError("pseudopotential folder mismatch")
        text = qe.input_text(move(c, pair, r), mesh, offset=1, forces=True)
        path = folder / "pw.in"
        if path.exists() and path.read_text() != text:
            raise ValueError(f"mismatched pw.in in {folder}")
        path.write_text(text)
        folders.append(folder)
    return folders


def orbits(c):
    """Zero-image representative and multiplicity for each nearest-pair orbit."""
    import spglib

    a = c.atoms
    x = a.get_scaled_positions()
    sym = spglib.get_symmetry((a.cell.array, x, a.numbers), symprec=1e-5)
    bonds = shells(c)[0].bonds

    def key(a, b):
        midpoint = np.round((a + b) / 2, 7) % 1
        diff = tuple(np.round(b - a, 7))
        return tuple(midpoint), min(diff, tuple(-t for t in diff))

    remaining = {key(x[b.i], x[b.j] + b.shift) for b in bonds}
    if len(remaining) != len(bonds):
        raise ValueError("Duplicated bond")
    for b in bonds:
        i, j = b.i, b.j
        if any(b.shift) or key(x[i], x[j]) not in remaining:
            continue
        orbit = {
            key(R @ x[i] + t, R @ x[j] + t)
            for R, t in zip(sym["rotations"], sym["translations"], strict=True)
        }
        if not orbit.issubset(remaining):
            raise ArithmeticError("inconsistent bond orbit")
        yield (i, j), len(orbit)
        remaining -= orbit
    if remaining:
        raise ValueError("Missing zero-shift representative")


def paths():
    for strain in (0.0, -0.02, 0.02):
        for c in qe.structure_set(qe.Plan()):
            for bond, count in orbits(c):
                yield qe.name(c, strain) + "_%d-%d" % bond, c.strained(strain), strain, bond, count


def datasets():
    """Higher-resolution PdD at all three strains and unstrained PdD₀.₇₅."""
    for name, c, strain, bond, count in paths():
        yield "paths", 2, name, c, strain, bond, count
        if c.name == "PdD" or (strain == 0 and c.name == "PdD075"):
            yield "fine", 4, name, c, strain, bond, count


def read_point(xml, c, bond, r, mesh):
    """Project the total force onto the symmetric path and validate the XML."""
    from io import BytesIO

    data = qe.parse_xml(BytesIO(xml), offset=1)
    result = parse(BytesIO(xml)).getroot().find("output")
    expected = move(c, bond, r)
    delta = (np.array(data["positions_a"]) - expected.positions) @ np.linalg.inv(
        expected.cell.array
    )
    if not (
        np.allclose(delta, np.rint(delta), atol=1e-7, rtol=0)
        and np.allclose(data["cell_a"], expected.cell.array, atol=1e-7, rtol=0)
        and data["symbols"] == expected.get_chemical_symbols()
        and data["electrons"] == sum(qe.ELECTRONS[s] for s in data["symbols"])
        and data["mesh"] == ([mesh] * 3 if np.isscalar(mesh) else list(mesh))
        and math.isclose(data["sigma_ev"], 0.20, abs_tol=1e-9)
        and data["cutoff_ry"] == 56
        and data["density_ry"] == 580
        and data["scf_error_ha"] < 5e-8
    ):
        raise ValueError("Unexpected geometry, electronic settings or convergence")
    forces = (
        np.array(result.findtext("forces").split(), float).reshape(len(expected), 3)
        * qe.HA_EV
        / qe.BOHR_A
    )
    i, j = bond
    axis = (expected.positions[j] - expected.positions[i]) / r
    slope = float((forces[i] - forces[j]) @ axis / 2)
    if not np.isfinite(forces).all() or np.linalg.norm(forces.sum(axis=0)) > 1e-4:
        raise ValueError("invalid total ionic force")
    fft = result.find("basis_set/fft_grid")
    return dict(
        r_a=r,
        energy_ha=data["total_energy_ha"],
        gradient_ev_a=slope,
        smearing_term_ha=float(result.findtext("total_energy/demet")),
        ewald_ha=float(result.findtext("total_energy/ewald")),
        scf_error_ha=data["scf_error_ha"],
        scf_steps=data["scf_steps"],
        pair_forces_ev_a=forces[[i, j]].tolist(),
        irreducible_k=len(data["bands_ev"]),
        fft=[int(fft.get(f"nr{k}")) for k in (1, 2, 3)],
        qe_version=data["qe_version"],
    )


def surface(c, bond, strain, count, mesh, load):
    """Create the reproducible path record from input decks and raw XML."""
    distance = c.atoms.get_distance(*bond)
    points = []
    for k, r in enumerate(radii(distance)):
        text = qe.input_text(move(c, bond, r), mesh, offset=1, forces=True)
        if load(f"{k:02d}/pw.in") != text.encode():
            raise ValueError("input geometry or parameters changed")
        point = read_point(load(f"{k:02d}/cf.xml"), c, bond, r, mesh)
        if k == 0:
            ref = point["energy_ha"]
        point["delta_ev"] = (point["energy_ha"] - ref) * qe.HA_EV
        points.append(point)
    return dict(
        material=c.name,
        strain=strain,
        pair=list(bond),
        multiplicity=count,
        reference_a=distance,
        mesh=mesh,
        offset=[1, 1, 1],
        volume_a3=c.atoms.get_volume(),
        pseudopotentials={qe.upf(s): qe.DIGESTS[s] for s in set(c.atoms.get_chemical_symbols())},
        points=points,
    )


def extract(task, folders, out):
    from .redistribution import archive

    label, mesh, name, c, strain, bond, count = task
    out = Path(out) / label / name
    out.mkdir(exist_ok=True, parents=True)
    for folder in folders:
        for s in set(c.atoms.get_chemical_symbols()):
            path = folder / "cf.save" / qe.upf(s)
            if hashlib.sha256(path.read_bytes()).hexdigest() != qe.DIGESTS[s]:
                raise ValueError("pseudopotential used by pw.x does not match")
        if "JOB DONE." not in (folder / "pw.log").read_text():
            raise ValueError("incomplete calculation")
    with ZipFile(out / "pw.zip", "w") as archive_file:
        for k, folder in enumerate(folders):
            for fn in ("pw.in", "cf.xml"):
                archive_file.writestr(
                    ZipInfo(f"{k:02d}/{fn}"), (folder / fn).read_bytes(), compress_type=ZIP_DEFLATED
                )
    with ZipFile(out / "pw.zip") as archive_file:
        record = surface(c, bond, strain, count, mesh, archive_file.read)
    archive(folders, out, bond, reference=0, restart=True)
    save_json(out / "surface.json", record)
    return record


def generate(work, output, pp, *, pw="pw.x", download=False, jobs=1, inputs_only=False):
    qe.potentials(pp, download=download)
    tasks = []
    for task in datasets():
        label, mesh, name, c, strain, bond, count = task
        folders = prepare(c, bond, mesh, Path(work) / label / name, pp)
        tasks.append((task, folders))
    total = sum(len(folders) for _, folders in tasks)
    if inputs_only:
        return {"paths": len(tasks), "inputs": total}
    import h5py  # noqa: F401

    exe = shutil.which(pw)
    if exe is None:
        raise FileNotFoundError("supply a Quantum ESPRESSO pw.x executable")

    def run(folder):
        if not (
            (folder / "cf.xml").exists()
            and (folder / "pw.log").exists()
            and "JOB DONE." in (folder / "pw.log").read_text()
            and (folder / "cf.save" / "charge-density.hdf5").exists()
        ):
            qe.run_one(folder, exe)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for task, folders in tasks:
            list(pool.map(run, folders))
            extract(task, folders, output)
    return {"paths": len(tasks), "scf_points": total}
