"""Published hydride and deuteride structures beyond the seven catalog crystals.

Every number in structures.json has a source link beside it. See docs/hydrides.md
for what is measured, what is calculated and what is assumed.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from importlib.resources import files

import numpy as np
from ase.neighborlist import neighbor_list
from ase.spacegroup import crystal

from ..crystals import D_MASS_U, Crystal, catalog, shells

# Neutral atomic mass (NIST), as used for the isotope scaling in docs/crystals.md.
H_MASS_U = 1.00782503223
ISOTOPE = math.sqrt(H_MASS_U / D_MASS_U)
# Assumed least uncertainty of one mode energy. PdH to PdD misses harmonic scaling by 7%.
MODE_FLOOR = 0.10


@dataclass(frozen=True, eq=False)
class Hydride:
    """A crystal with the low, middle and high D vibrational energies to try, in meV."""

    crystal: Crystal
    modes_mev: tuple[float, float, float]
    group: str  # catalog, ambient or pressure
    record: dict = field(default_factory=dict)

    @property
    def name(self) -> str:
        return self.crystal.name


def records() -> dict[str, dict]:
    """Return the sourced records exactly as stored."""
    return json.loads(files(__package__).joinpath("structures.json").read_text("utf-8"))


def _modes(low: float, high: float) -> tuple[float, float, float]:
    middle = (low + high) / 2
    return min(low, middle * (1 - MODE_FLOOR)), middle, max(high, middle * (1 + MODE_FLOOR))


def cell(record: dict, *, minor: bool = False):
    """Expand one record to an ASE cell. D sites are labeled H and carry their occupancy.

    Minor sites are alternatives to the kept ones. Include them only to inspect spacings
    between sites that are never filled together.
    """
    d_sites = record["deuterium"] + (record["minor"] if minor else [])
    basis = [(host, xyz, 1.0) for host, *xyz in record["hosts"]]
    basis += [("H", xyz, occupancy) for *xyz, occupancy in d_sites]
    atoms = crystal(
        [b[0] for b in basis],
        [b[1] for b in basis],
        spacegroup=record["spacegroup"],
        cellpar=record["cell"],
        onduplicates="error",
    )
    kinds = atoms.arrays.pop("spacegroup_kinds")
    atoms.info.clear()
    atoms.set_array("filled", np.array([basis[k][2] for k in kinds]))
    return atoms


def load() -> dict[str, Hydride]:
    """Build the additional structures with every kept D site full."""
    result = {}
    for name, r in records().items():
        scale = ISOTOPE if r["mode_isotope"] == "H" else 1.0
        modes = _modes(*(scale * m for m in r["mode_mev"]))
        group = "pressure" if r["pressure_gpa"] else "ambient"
        result[name] = Hydride(Crystal(name, cell(r), modes[1], r["notes"]), modes, group, r)
    return result


def originals() -> dict[str, Hydride]:
    """Wrap the seven catalog crystals with the same least mode uncertainty."""
    return {
        name: Hydride(c, _modes(c.quantum_mev, c.quantum_mev), "catalog")
        for name, c in catalog().items()
    }


def filled_pairs(hydride: Hydride) -> float:
    """Smallest share of closest pairs that must be filled on both sites at once.

    Two sites with occupancies p and q are both filled in at least p + q - 1 of all
    cells, whatever the ordering. Zero would mean the spacing might never occur.
    """
    atoms = hydride.crystal.atoms
    if "filled" not in atoms.arrays:
        return 1.0
    filled = atoms.arrays["filled"]
    return max(0.0, min(filled[b.i] + filled[b.j] - 1 for b in shells(hydride.crystal)[0].bonds))


def closest_metal_a(hydride: Hydride) -> float:
    """Shortest distance from a D site to any other element, in Å."""
    i, j, d = neighbor_list("ijd", hydride.crystal.atoms, 3.5)
    numbers = hydride.crystal.atoms.numbers
    return float(d[(numbers[i] == 1) & (numbers[j] != 1)].min())
