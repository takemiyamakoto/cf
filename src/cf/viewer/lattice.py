"""Quantum vibrations of every atom and the electron density around them.

Quantum ESPRESSO supplies the forces after moving one atom at a time. The step
is sqrt(3) times the expected quantum and thermal spread of that atom. For a
well with quadratic and quartic terms along that axis, force over displacement
at that distance is the spring constant of the best harmonic description at
300 K. The well around deuterium in palladium is far from harmonic. There a second,
shorter step and a diagonal step also measure how it stiffens along and between
the axes, and the spring constants are solved together with the spread they give.
Lengths in Å, energies in eV, masses in u.
"""

from __future__ import annotations

import argparse
import itertools
import math
import shutil
import subprocess
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np
import spglib
from scipy import constants
from scipy.ndimage import map_coordinates
from scipy.optimize import brentq

from .. import qe, study

MESH = 4  # half-shifted, as in the pair paths
GRID = 32  # density samples along each cell edge
TEMPERATURE_K = 300.0
STRAINS = (0.0, -0.02, 0.02)
AXES = np.vstack((np.eye(3), -np.eye(3)))
EDGES = np.array([v for v in itertools.product((-1, 0, 1), repeat=3) if np.abs(v).sum() == 2])
WAYS = np.vstack((AXES, EDGES / math.sqrt(2)))
METAL_SPREAD_A = 0.07
SHORT_STEP_A = 0.22  # extra deuterium steps in the palladium crystals
EDGE_STEP_A = 0.32
KT = constants.k / constants.eV * TEMPERATURE_K
# hbar^2 / (1 u * 1 Å^2) in eV
H2M = constants.hbar**2 / (constants.atomic_mass * 1e-20 * constants.eV)
FILES = ("pw.in", "pw.log", "cf.xml")


def spread(mass_u, energy_ev):
    """Standard deviation along one axis of a harmonic atom at 300 K."""
    return math.sqrt(H2M / (2 * mass_u * energy_ev) / math.tanh(energy_ev / (2 * KT)))


def cases():
    for c in study.structure_set(study.Plan()):
        for strain in STRAINS:
            yield qe.name(c, strain), c.strained(strain)


def symmetry(c):
    """Cartesian rotations with the atom each site is carried to."""
    a = c.atoms
    cell, x = a.cell.array, a.get_scaled_positions()
    ops = spglib.get_symmetry((cell, x, a.numbers), symprec=1e-6)
    result = []
    for m, t in zip(ops["rotations"], ops["translations"], strict=True):
        rot = np.round(cell.T @ m @ np.linalg.inv(cell.T), 12)
        delta = (x @ m.T + t)[:, None] - x[None]
        match = np.linalg.norm((delta - np.rint(delta)) @ cell, axis=2) < 1e-5
        if not (match.sum(1) == 1).all():
            raise ArithmeticError("symmetry does not permute the sites")
        result.append((rot, match.argmax(1)))
    return result


def _soft(c, atom):
    """Deuterium in palladium, where one step cannot describe the well."""
    return c.atoms.numbers[atom] == 1 and 46 in c.atoms.numbers


def displacements(c):
    """The fewest (atom, direction) moves whose images cover every atom and direction."""
    ops, done, chosen = symmetry(c), set(), []
    for atom in range(len(c.atoms)):
        for way in range(len(WAYS) if _soft(c, atom) else len(AXES)):
            if (atom, way) in done:
                continue
            chosen.append((atom, way))
            done.update((int(perm[atom]), _turn(rot, way)) for rot, perm in ops)
    return chosen


def _turn(rot, way):
    """Index of the direction that a rotation carries `way` to, or -1."""
    hit = np.flatnonzero(np.linalg.norm(WAYS - rot @ WAYS[way], axis=1) < 1e-8)
    return int(hit[0]) if len(hit) else -1


def step(c, atom):
    if c.atoms.numbers[atom] != 1:
        return round(math.sqrt(3) * METAL_SPREAD_A, 3)
    return round(math.sqrt(3) * spread(c.atoms.get_masses()[atom], c.quantum_mev / 1000), 3)


def steps(c, atom, way):
    """Label suffix and length of every step taken by an atom in one direction."""
    if way >= len(AXES):
        return {"e": EDGE_STEP_A}
    return {"": step(c, atom)} | ({"s": SHORT_STEP_A} if _soft(c, atom) else {})


def geometries(c):
    """The rest geometry and each displaced atom."""
    yield "rest", c.atoms
    for atom, way in displacements(c):
        for suffix, length in steps(c, atom, way).items():
            a = c.atoms.copy()
            a.positions[atom] += length * WAYS[way]
            yield f"{atom:02d}-{way}{suffix}", a


def decks(c):
    for label, atoms in geometries(c):
        yield label, qe.input_text(atoms, MESH, offset=1, forces=True)


PP = """&INPUTPP
 prefix='cf', outdir='./', filplot='rho.dat', plot_num=0
/
&PLOT
 nfile=1, filepp(1)='rho.dat', iflag=3, output_format=6, fileout='rho.cube'
/
"""


def _finished(folder, log):
    path = folder / log
    return path.exists() and "JOB DONE." in path.read_text(errors="replace")


def execute(folder, text, pseudo, pw, pp):
    """Run or resume one calculation. Matching finished runs are kept."""
    folder.mkdir(parents=True, exist_ok=True)
    link = folder / "pseudo"
    if not link.exists():
        link.symlink_to(Path(pseudo).resolve(), target_is_directory=True)
    deck = folder / "pw.in"
    if deck.exists() and deck.read_text() != text:
        raise ValueError(f"use a new directory for different inputs: {folder}")
    deck.write_text(text)
    if not _finished(folder, "pw.log"):
        qe.run_one(folder, pw)
    if folder.name == "rest" and not _finished(folder, "pp.log"):
        (folder / "pp.in").write_text(PP)
        with (folder / "pp.log").open("w") as log:
            subprocess.run([pp, "-in", "pp.in"], cwd=folder, stdout=log, stderr=log, check=True)
    for item in (folder / "cf.save").glob("*.hdf5"):
        item.unlink()
    return folder


def generate(work, pseudo, pw, pp, jobs, strains=STRAINS):
    qe.potentials(pseudo)
    pw, pp = (str(Path(shutil.which(x)).resolve()) for x in (pw, pp))
    tasks = [
        (Path(work) / name / label, text)
        for name, c in sorted(cases(), key=lambda x: STRAINS.index(float(x[0].rsplit("_", 1)[1])))
        if float(name.rsplit("_", 1)[1]) in strains
        for label, text in decks(c)
    ]
    with ThreadPoolExecutor(jobs) as pool:
        for n, folder in enumerate(pool.map(lambda t: execute(*t, pseudo, pw, pp), tasks), 1):
            print(f"{n}/{len(tasks)} {folder.parent.name}/{folder.name}", flush=True)


# ---------- archive ----------


def _read(xml, atoms):
    """Forces in eV/Å from one run, after checking geometry and settings."""
    from xml.etree.ElementTree import fromstring

    data = qe.parse_xml(BytesIO(xml), offset=1)
    delta = (np.array(data["positions_a"]) - atoms.positions) @ np.linalg.inv(atoms.cell.array)
    if not (
        np.allclose(delta, np.rint(delta), atol=1e-7, rtol=0)
        and np.allclose(data["cell_a"], atoms.cell.array, atol=1e-7, rtol=0)
        and data["symbols"] == atoms.get_chemical_symbols()
        and data["mesh"] == [MESH] * 3
        and math.isclose(data["sigma_ev"], 0.20, abs_tol=1e-9)
        and (data["cutoff_ry"], data["density_ry"]) == (56, 580)
        and data["scf_error_ha"] < 1e-7
    ):
        raise ValueError("unexpected geometry, electronic settings or convergence")
    text = fromstring(xml).findtext("output/forces")
    forces = np.array(text.split(), float).reshape(len(atoms), 3) * qe.HA_EV / qe.BOHR_A
    if not np.isfinite(forces).all() or np.linalg.norm(forces.sum(axis=0)) > 1e-3:
        raise ValueError("invalid total ionic force")
    return forces


def resample(density):
    """Periodic density on a GRID³ mesh, interpolated in the logarithm to avoid ringing."""
    where = np.stack(
        np.meshgrid(*(np.arange(GRID) * n / GRID for n in density.shape), indexing="ij")
    )
    return np.exp(
        map_coordinates(np.log(np.maximum(density, 1e-6)), where, order=3, mode="grid-wrap")
    )


def archive(work, out):
    """Keep every input, log and XML file, with the resampled densities."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    fields = {}
    with ZipFile(out / "pw.zip.tmp", "w") as zipped:
        for name, c in cases():
            for label, text in decks(c):
                folder = Path(work) / name / label
                if (folder / "pw.in").read_text() != text or not _finished(folder, "pw.log"):
                    raise ValueError(f"unfinished or different calculation in {folder}")
                for file in FILES:
                    data = (folder / file).read_bytes()
                    zipped.writestr(
                        ZipInfo(f"{name}/{label}/{file}"), data, compress_type=ZIP_DEFLATED
                    )
            cube = Path(work) / name / "rest" / "rho.cube"
            # qe.cube converts a density of states, so undo its division by one Ry.
            density = qe.cube(cube, c.atoms.cell.array) * qe.RY_EV
            electrons = sum(qe.ELECTRONS[s] for s in c.atoms.get_chemical_symbols())
            if not math.isclose(density.mean() * c.atoms.get_volume(), electrons, rel_tol=2e-3):
                raise ValueError(f"density of {name} does not hold {electrons} electrons")
            fields[name] = resample(density).astype("<f4")
    np.savez_compressed(out / "density.npz", **fields)
    (out / "pw.zip.tmp").replace(out / "pw.zip")


# ---------- vibrations ----------


def _responses(c, forces, suffix):
    """Force over displacement for every atom and direction, filled in by symmetry."""
    n, ops = len(c.atoms), symmetry(c)
    total, count = np.zeros((n, len(WAYS), n, 3)), np.zeros((n, len(WAYS)))
    for atom, way in displacements(c):
        length = steps(c, atom, way).get(suffix)
        if length is None:
            continue
        moved = (forces["rest"] - forces[f"{atom:02d}-{way}{suffix}"]) / length
        for rot, perm in ops:
            to = _turn(rot, way)
            if to >= 0:
                total[perm[atom], to, perm] += moved @ rot.T
                count[perm[atom], to] += 1
    with np.errstate(invalid="ignore"):
        return total / count[:, :, None, None]


def _columns(c, forces, spread_a):
    """Response of all atoms to a unit move of each atom along x, y and z.

    Opposite steps cancel the cubic part of a well. For deuterium in palladium the
    force constant is averaged over a cloud of width `spread_a` in a quartic well.
    """
    long = _responses(c, forces, "")
    result = (long[:, :3] - long[:, 3:6]) / 2
    soft = [i for i in range(len(c.atoms)) if _soft(c, i)]
    if soft and spread_a is not None:
        short, edge = _responses(c, forces, "s"), _responses(c, forces, "e")
        a, b = step(c, soft[0]) ** 2, SHORT_STEP_A**2
        near = (short[:, :3] - short[:, 3:6]) / 2

        def straight(square):
            return near + (result - near) * (square - b) / (a - b)

        value = straight(3 * spread_a**2)
        for x, y in itertools.permutations(range(3), 2):
            # Odd in x and even in y. Each component of the step is shorter by sqrt(2).
            signs = WAYS[6:, x] * (WAYS[6:, y] != 0)
            both = np.tensordot(signs, np.nan_to_num(edge[:, 6:]), (0, 1)) / 2
            slope = (both - straight(EDGE_STEP_A**2 / 2)[:, x]) * 2 / EDGE_STEP_A**2
            value[:, x] += slope * spread_a**2
        result[soft] = value[soft]
    if not np.isfinite(result).all():
        raise ArithmeticError("the displacements do not cover every site and axis")
    return result


def force_constants(c, forces, spread_a=None):
    """Spring constants between sites, each summed over periodic images, in eV/Å².

    `forces` maps every label from `geometries` to a force array.
    """
    n = len(c.atoms)
    k = _columns(c, forces, spread_a).reshape(3 * n, 3 * n)
    soft = np.repeat([_soft(c, i) for i in range(n)], 3)
    if spread_a is not None:
        # The averaged springs of a soft deuteron describe both ends of each spring.
        k[np.ix_(~soft, soft)] = k[np.ix_(soft, ~soft)].T
    asymmetry = float(np.max(abs(k - k.T)))
    k = (k + k.T) / 2
    blocks = k.reshape(n, 3, n, 3)
    # A rigid shift of the whole crystal costs no energy.
    drift = blocks.sum(axis=2)
    for i in range(n):
        blocks[i, :, i] -= (drift[i] + drift[i].T) / 2
    k = blocks.reshape(3 * n, 3 * n)
    return (k + k.T) / 2, asymmetry


def images(c, k):
    """Split each spring among the nearest images of the partner atom.

    One cell gives only the sum over images. Equidistant images share it as
    central plus sideways springs, which keeps the sum exact.
    """
    n, cell, x = len(c.atoms), c.atoms.cell.array, c.atoms.get_scaled_positions()
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3)))
    result = []
    for i, j in itertools.product(range(n), repeat=2):
        total = k[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]
        if i == j:
            result.append((i, j, np.zeros(3), total))
            continue
        vectors = (x[j] - x[i] + shifts) @ cell
        d = np.linalg.norm(vectors, axis=1)
        near = np.flatnonzero(d < d.min() + 1e-4)
        axes = vectors[near] / d[near, None]
        along = np.einsum("ra,rb->rab", axes, axes)
        mean = along.mean(axis=0)
        split = np.zeros_like(along)
        if len(near) > 1 and np.ptp(np.linalg.eigvalsh(mean)) > 1e-6:
            basis = np.stack((mean.ravel(), (np.eye(3) - mean).ravel()), axis=1)
            central, sideways = np.linalg.lstsq(basis, total.ravel() / len(near), rcond=None)[0]
            split = (central - sideways) * (along - mean)
        for r, extra in zip(near, split, strict=True):
            result.append((i, j, shifts[r].astype(float), total / len(near) + extra))
    return result


def modes(c, springs, q):
    """Vibrational energies in eV and mass-weighted patterns at fractional wave vectors.

    `q` has shape (..., 3). The results have shapes (..., 3N) and (..., 3N, N, 3).
    """
    q = np.asarray(q, float)
    points = q.reshape(-1, 3)
    n, masses = len(c.atoms), c.atoms.get_masses()
    first, second, shifts, blocks = (np.array(x) for x in zip(*springs, strict=True))
    blocks = blocks / np.sqrt(masses[first] * masses[second])[:, None, None]
    phase = np.exp(2j * np.pi * points @ shifts.T)
    d = np.zeros((n, n, len(points), 3, 3), complex)
    np.add.at(d, (first, second), phase.T[:, :, None, None] * blocks[:, None])
    d = d.transpose(2, 0, 3, 1, 4).reshape(-1, 3 * n, 3 * n)
    adjoint = d.conj().transpose(0, 2, 1)
    if np.max(abs(d - adjoint)) > 1e-8:
        raise ArithmeticError("the springs are not reciprocal")
    w2, e = np.linalg.eigh((d + adjoint) / 2)
    energies = np.sign(w2) * np.sqrt(abs(w2) * H2M)
    patterns = e.transpose(0, 2, 1)
    shape = q.shape[:-1]
    return energies.reshape(*shape, 3 * n), patterns.reshape(*shape, 3 * n, n, 3)


def amplitudes(c, energies, patterns):
    """Displacement of every atom at one standard deviation of each mode at 300 K."""
    size = np.sqrt(H2M / (2 * energies) / np.tanh(energies / (2 * KT)))
    return patterns * size[..., None, None] / np.sqrt(c.atoms.get_masses())[:, None]


class Unstable(ArithmeticError):
    """A vibration with no restoring force."""


def covariance(c, springs, mesh=8):
    """Displacement covariance (3N, 3N) in Å² inside one cell, averaged over a shifted mesh."""
    n = len(c.atoms)
    points = (np.arange(mesh) + 0.5) / mesh - 0.5
    q = np.array(list(itertools.product(points[points > 0], points, points)))
    energies, patterns = modes(c, springs, q)
    lowest = float(energies.min())
    if lowest <= 0:
        raise Unstable(f"{c.name} has an unstable vibration")
    u = amplitudes(c, energies, patterns).reshape(-1, 3 * n)
    # The opposite wave vectors contribute the complex conjugate.
    return 2 * (u.T @ u.conj()).real / mesh**3, lowest


# ---------- records for the page ----------

# Half-shifted 2×2×2 wave vectors, one from each ± pair. They average smoothly
# over the vibrations and exclude the zero-energy shift of the whole crystal.
PAGE_Q = np.array([(0.25, y, z) for y in (-0.25, 0.25) for z in (-0.25, 0.25)])
DENSITY_RANGE = (0.02, 20.0)  # electrons per Å³ at bytes 0 and 255


def load(source):
    """Yield (name, crystal, forces, density) from the archive, checking every run."""
    source = Path(source)
    with ZipFile(source / "pw.zip") as zipped, np.load(source / "density.npz") as fields:
        for name, c in cases():
            forces = {}
            for label, atoms in geometries(c):
                text = qe.input_text(atoms, MESH, offset=1, forces=True)
                if zipped.read(f"{name}/{label}/pw.in").decode() != text:
                    raise ValueError(f"archived input differs for {name}/{label}")
                forces[label] = _read(zipped.read(f"{name}/{label}/cf.xml"), atoms)
            yield name, c, forces, fields[name]


def density_bytes(c, density):
    """Logarithmic density in one byte, with exact crystal symmetry so it compresses well."""
    a, n = c.atoms, density.shape[0]
    grid = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), axis=-1).reshape(-1, 3)
    ops = spglib.get_symmetry((a.cell.array, a.get_scaled_positions(), a.numbers), symprec=1e-6)
    total, used = np.zeros(n**3), 0
    for m, t in zip(ops["rotations"], ops["translations"], strict=True):
        shift = t * n
        if np.max(abs(shift - np.rint(shift))) > 1e-6:
            continue
        image = (grid @ m.T + np.rint(shift).astype(int)) % n
        total += density[tuple(image.T)]
        used += 1
    low, high = np.log(DENSITY_RANGE)
    level = (np.log(np.maximum(total / used, 1e-9)) - low) / (high - low)
    return np.rint(255 * np.clip(np.round(level, 9), 0, 1)).astype(np.uint8)


def matched_spread(c, forces):
    """The deuterium spread in Å that its own averaged spring constants reproduce.

    A trial cloud narrower than the flat bottom of a shallow well does not feel the
    walls and would spread without limit. That trial is too narrow. The solution
    itself must be stable.
    """
    hydrogen = np.repeat(c.atoms.numbers == 1, 3)
    narrow, wide = 0.12, 0.35

    def excess(width):
        k, _ = force_constants(c, forces, width)
        try:
            cov, _ = covariance(c, images(c, k), mesh=4)
        except Unstable:
            return -1.0
        return width - math.sqrt(np.diag(cov)[hydrogen].mean())

    if excess(wide) <= 0:
        raise Unstable(f"{c.name} has no stable deuterium spread below {wide} Å")
    return brentq(excess, narrow, wide, xtol=1e-4)


def vibrations(c, forces):
    """Springs, displacement covariance and the page's sampled modes for one crystal."""
    width = matched_spread(c, forces) if 46 in c.atoms.numbers else None
    k, asymmetry = force_constants(c, forces, width)
    springs = images(c, k)
    cov, lowest = covariance(c, springs)
    energies, patterns = modes(c, springs, PAGE_Q)
    if energies.min() <= 0:
        raise ArithmeticError(f"{c.name} has an unstable sampled vibration")
    # Eight wave vectors share the variance. Each ± pair carries the same pattern.
    moves = amplitudes(c, energies, patterns) / math.sqrt(2 * len(PAGE_Q))
    variance = np.diag(cov).reshape(-1, 3).mean(axis=1)
    hydrogen = c.atoms.numbers == 1
    return dict(
        springs=k,
        covariance=cov,
        lowest_ev=lowest,
        asymmetry=asymmetry,
        energies_ev=energies,
        moves=moves,
        spread_metal_a=float(np.sqrt(variance[~hydrogen].mean())),
        spread_d_a=float(np.sqrt(variance[hydrogen].mean())),
    )


def pair_blur(c, pair, cov):
    """Motion of each deuteron left out by the separation: shared and sideways.

    Returns two 3×3 factors L. L applied to three standard normal numbers gives
    the displacement from the point fixed by the separation. Motion that changes
    the separation is removed here because the pair model supplies it.
    """
    i, j = pair
    axis = c.atoms.positions[j] - c.atoms.positions[i]
    along = np.outer(axis, axis) / (axis @ axis)
    index = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
    joint = cov[np.ix_(index, index)]
    keep = np.block([[np.eye(3) - along / 2, along / 2], [along / 2, np.eye(3) - along / 2]])
    joint = keep @ joint @ keep.T
    result = []
    for s in (slice(0, 3), slice(3, 6)):
        w, e = np.linalg.eigh(joint[s, s])
        result.append((e * np.sqrt(np.maximum(w, 0))) @ e.T)
    return result


def pair_energy(c, pair, k):
    """Energy quantum of the pair stretch with every other atom held still, in eV."""
    i, j = pair
    axis = c.atoms.positions[j] - c.atoms.positions[i]
    axis /= np.linalg.norm(axis)
    u = np.zeros(3 * len(c.atoms))
    u[3 * i : 3 * i + 3], u[3 * j : 3 * j + 3] = -axis / 2, axis / 2
    return math.sqrt(max(u @ k @ u, 0) * H2M / (c.atoms.get_masses()[i] / 2))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m cf.viewer.lattice", description=__doc__)
    parser.add_argument("--work", type=Path, default=Path("run/lattice"))
    parser.add_argument("--out", type=Path, default=Path("results/lattice"))
    parser.add_argument("--pseudo", type=Path, required=True)
    parser.add_argument("--pw", default="pw.x")
    parser.add_argument("--pp", default="pp.x")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    generate(args.work, args.pseudo, args.pw, args.pp, args.jobs)
    archive(args.work, args.out)


if __name__ == "__main__":
    main()
