"""Ordered periodic crystal models. Lengths in Å, vibrational quanta in meV."""

from __future__ import annotations

import json
import math
import re
from dataclasses import dataclass, replace
from importlib.resources import files
from itertools import combinations, product
from pathlib import Path

import numpy as np
import spglib
from ase import Atoms
from ase.io import read
from ase.neighborlist import neighbor_list
from scipy.spatial import cKDTree

# Neutral atomic mass for lattice motion (NIST, isotopic composition of hydrogen).
D_MASS_U = 2.01410177812
_FCC = np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]]) / 2
_SITES = {
    "octahedral": (_FCC + 0.5) % 1,
    "tetrahedral": np.array(list(product((0.25, 0.75), repeat=3))),
}


@dataclass(frozen=True, eq=False)
class Crystal:
    """Periodic geometry and a representative D vibrational energy.

    Supply an ordered ASE structure. Every H site is interpreted as D.
    The constructor takes a copy. Treat its mutable ASE atoms as read-only.
    """

    name: str
    atoms: Atoms
    quantum_mev: float
    notes: str = ""

    def __post_init__(self) -> None:
        if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]*", self.name):
            raise ValueError("Use a simple alphanumeric, hyphen or underscore crystal name")
        if not math.isfinite(self.quantum_mev) or self.quantum_mev <= 0:
            raise ValueError("D vibrational energy in meV must be finite and positive")
        atoms = self.atoms.copy()
        if not atoms.pbc.all() or not np.isfinite(atoms.cell.array).all():
            raise ValueError("A finite three-dimensionally periodic unit cell is required")
        if np.linalg.matrix_rank(atoms.cell.array) != 3:
            raise ValueError("Crystal unit cell is singular")
        if not np.isfinite(atoms.positions).all():
            raise ValueError("Expected finite crystal coordinates")
        d_mask = atoms.numbers == 1
        if not d_mask.any():
            raise ValueError("No hydrogen isotope sites to assign as deuterium")
        for site in atoms.info.get("occupancy", {}).values():
            if len(site) != 1 or not all(
                math.isclose(float(value), 1.0, abs_tol=1e-8) for value in site.values()
            ):
                raise ValueError("Represent partial occupancies with an explicit ordered supercell")
        fractional = atoms.get_scaled_positions(wrap=True)
        if cKDTree(fractional, boxsize=1.0).query_pairs(1e-8):
            raise ValueError("Coincident sites, including periodic copies, are invalid")
        masses = atoms.get_masses()
        masses[d_mask] = D_MASS_U
        atoms.set_masses(masses)
        object.__setattr__(self, "atoms", atoms)

    @classmethod
    def from_cif(
        cls, path: str | Path, *, name: str, quantum_mev: float, notes: str = ""
    ) -> Crystal:
        """Read one CIF structure via ASE, expanding its space group."""
        structures = read(path, format="cif", index=":", fractional_occupancies=True)
        if len(structures) != 1:
            raise ValueError("Supply exactly one crystal structure per CIF")
        return cls(name, structures[0], quantum_mev, notes)

    @property
    def deuteron_count(self) -> int:
        return int(np.count_nonzero(self.atoms.numbers == 1))

    @property
    def density_d_m3(self) -> float:
        return self.deuteron_count * 1e30 / self.atoms.get_volume()

    def strained(self, strain: float) -> Crystal:
        """Apply fractional isotropic linear strain, keeping the input quantum fixed."""
        if not math.isfinite(strain) or strain <= -1:
            raise ValueError("Strain must be finite and greater than -1")
        atoms = self.atoms.copy()
        atoms.set_cell(atoms.cell * (1 + strain), scale_atoms=True, apply_constraint=False)
        return replace(self, atoms=atoms)


@dataclass(frozen=True)
class Bond:
    """An undirected periodic D pair, with one representative orientation."""

    i: int
    j: int
    shift: tuple[int, int, int]
    vector_a: tuple[float, float, float]


@dataclass(frozen=True)
class Shell:
    """A group of D pairs at a common radius, including periodic images."""

    distance_a: float
    pairs_per_cell: float
    bonds: tuple[Bond, ...] = ()


def shells(crystal: Crystal, cutoff_a: float = 4.2) -> list[Shell]:
    """Count each D-D bond once within an inclusive radial cutoff in Å.

    For a periodic self-pair (i == j, nonzero image), retain exactly one
    of shifts S and -S. Excluding these bonds loses whole shells in small cells.
    """
    if not math.isfinite(cutoff_a) or cutoff_a <= 0:
        raise ValueError("Cutoff in Å must be finite and positive")
    atoms = crystal.atoms
    d_indices = np.flatnonzero(atoms.numbers == 1)
    i, j, images, vectors = neighbor_list("ijSD", atoms[d_indices], cutoff_a + 1e-10)
    bonds = []
    for ii, jj, image, vec in zip(i, j, images, vectors, strict=True):
        if ii > jj:
            continue
        shift = tuple(map(int, image))
        if ii == jj and shift <= (0, 0, 0):
            continue
        bond = Bond(int(d_indices[ii]), int(d_indices[jj]), shift, tuple(map(float, vec)))
        bonds.append((float(np.linalg.norm(vec)), bond))
    bonds.sort(key=lambda item: (item[0], item[1].i, item[1].j, item[1].shift))
    result = []
    start = 0
    while start < len(bonds):
        stop = start + 1
        while stop < len(bonds) and bonds[stop][0] - bonds[start][0] <= 1e-8:
            stop += 1
        group = bonds[start:stop]
        radius = math.fsum(d for d, _ in group) / len(group)
        result.append(Shell(radius, float(len(group)), tuple(b for _, b in group)))
        start = stop
    return result


def catalog() -> dict[str, Crystal]:
    """Build fresh reference cells from the sourced records in materials.json."""
    records = json.loads(files(__package__).joinpath("materials.json").read_text("utf-8"))
    result = {}
    for name, record in records.items():
        a = record["a_angstrom"]
        c = record.get("c_angstrom", a)
        d = np.delete(_SITES[record["sites"]], record.get("vacancies", ()), axis=0)
        atoms = Atoms(
            [record["host"]] * len(_FCC) + ["H"] * len(d),
            scaled_positions=np.vstack((_FCC, d)),
            cell=[a, a, c],
            pbc=True,
        )
        result[name] = Crystal(name, atoms, record["quantum_mev"], record["notes"])
    return result


@dataclass(frozen=True)
class Ordering:
    """A representative vacancy pattern with its orbit size in the parent cell."""

    crystal: Crystal
    multiplicity: int
    removed: tuple[int, ...]


def _d_permutations(crystal: Crystal, symprec_a: float) -> list[tuple[int, ...]]:
    atoms = crystal.atoms
    lattice = atoms.cell.array
    scaled = atoms.get_scaled_positions(wrap=True)
    symmetry = spglib.get_symmetry((lattice, scaled, atoms.numbers), symprec=symprec_a)
    if symmetry is None:
        raise ValueError("Could not determine symmetry for this cell")
    sites = scaled[atoms.numbers == 1]
    tree = cKDTree(sites, boxsize=1.0)
    permutations = set()
    for rotation, translation in zip(symmetry["rotations"], symmetry["translations"], strict=True):
        transformed = sites @ rotation.T + translation
        _, target = tree.query(transformed)
        diff = transformed - sites[target]
        error = np.linalg.norm((diff - np.rint(diff)) @ lattice, axis=1).max()
        if len(set(target)) != len(sites) or error > symprec_a:
            raise ValueError("Ambiguous D site symmetry. Check cell or reduce symprec_a")
        permutations.add(tuple(map(int, target)))
    return sorted(permutations)


def vacancy_orderings(
    crystal: Crystal, n_vacancies: int, *, symprec_a: float = 1e-5, max_patterns: int = 50_000
) -> list[Ordering]:
    """Enumerate vacancy patterns modulo the parent cell's space group.

    Use an explicit supercell to allow longer periods. Each configuration keeps
    the parent lattice, remaining positions and vibrational energy unchanged.
    Multiplicities count symmetry-equivalent patterns, without Boltzmann weighting.
    """
    indices = np.flatnonzero(crystal.atoms.numbers == 1).tolist()
    if not isinstance(n_vacancies, int) or not 0 <= n_vacancies < len(indices):
        raise ValueError("Use an integer vacancy count and retain at least one D atom")
    if not math.isfinite(symprec_a) or symprec_a <= 0:
        raise ValueError("symprec_a must be finite and positive")
    if math.comb(len(indices), n_vacancies) > max_patterns:
        raise ValueError("Too many vacancy patterns for exhaustive enumeration")
    if not n_vacancies:
        return [Ordering(crystal, 1, ())]
    permutations = _d_permutations(crystal, symprec_a)
    unseen = set(combinations(range(len(indices)), n_vacancies))
    result = []
    for pattern in combinations(range(len(indices)), n_vacancies):
        if pattern not in unseen:
            continue
        orbit = {tuple(sorted(p[i] for i in pattern)) for p in permutations}
        if pattern not in orbit or not orbit <= unseen:
            raise ValueError("Inconsistent orbit partition. Check symmetry tolerance")
        unseen.difference_update(orbit)
        removed = tuple(indices[i] for i in pattern)
        remaining = [i for i in range(len(crystal.atoms)) if i not in removed]
        atoms = crystal.atoms[remaining]
        # Remove CIF metadata describing the higher-symmetry, occupied parent.
        for key in ("spacegroup", "occupancy", "unit_cell"):
            atoms.info.pop(key, None)
        atoms.arrays.pop("spacegroup_kinds", None)
        name = f"{crystal.name}_v{n_vacancies}_{len(result) + 1}"
        notes = f"{crystal.notes} Frozen parent geometry and quantum. Removed sites {removed}."
        result.append(
            Ordering(Crystal(name, atoms, crystal.quantum_mev, notes), len(orbit), removed)
        )
    return result
