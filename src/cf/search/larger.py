"""Cells with two metal atoms and one or two D pairs at a chosen spacing.

The cell is tetragonal with edges a, a and c. The first metal atom sits at the corner. The
second one and the centre of each pair can be anywhere, and every pair points along c.
With equal metals at the corner and the body centre, and equal pairs half a cell diagonal
apart, this is two copies of a body-centred cell from `cells`. Lengths in Å, energies in eV.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from ase import Atoms

from .cells import _IMAGES, METAL_D, METAL_METAL, Point

BODY = (0.5, 0.5, 0.5)


@dataclass(frozen=True)
class Larger:
    """One structure. hosts holds two metal symbols, or is empty for deuterium alone."""

    hosts: tuple[str, ...]
    spacing: float
    volume: float  # of the whole cell
    ratio: float  # c/a
    centres: tuple[tuple[float, float, float], ...]  # of each pair, in units of a, a and c
    second: tuple[float, float, float] = BODY  # second metal atom, in the same units

    @property
    def edges(self) -> np.ndarray:
        a = (self.volume / self.ratio) ** (1 / 3)
        return np.array([a, a, a * self.ratio])

    def atoms(self) -> Atoms:
        edges = self.edges
        half = np.array([0, 0, self.spacing / 2])
        places = [np.zeros(3), np.multiply(self.second, edges)][: len(self.hosts)]
        for centre in self.centres:
            mid = np.multiply(centre, edges)
            places += [mid - half, mid + half]
        symbols = [*self.hosts, *["H", "H"] * len(self.centres)]
        return Atoms(symbols, positions=places, cell=np.diag(edges), pbc=True)


def doubled(p: Point, hosts=None) -> Larger:
    """Two copies of a one-metal cell, with both metals replaced if `hosts` is given."""
    hosts = hosts or ((p.host,) * 2 if p.host else ())
    centre = (p.x, p.y, p.z)
    return Larger(
        tuple(hosts), p.spacing, 2 * p.volume, p.ratio, (centre, tuple(v + 0.5 for v in centre))
    )


def allowed(p: Larger) -> bool:
    """True if no two deuterons are closer than a pair and no atoms overlap."""
    atoms = p.atoms()
    x, metal = atoms.positions, atoms.numbers != 1
    shifts = _IMAGES @ atoms.cell.array
    d = np.linalg.norm(x[:, None, None] - x[None, :, None] - shifts, axis=-1)
    d[np.arange(len(x)), np.arange(len(x)), len(shifts) // 2] = np.inf  # an atom and itself
    if metal.any():
        if d[np.ix_(metal, metal)].min() < METAL_METAL or d[np.ix_(metal, ~metal)].min() < METAL_D:
            return False
    return bool(d[np.ix_(~metal, ~metal)].min() > p.spacing - 1e-6)


def mesh(p: Larger, step=0.6) -> tuple[int, int, int]:
    """Momentum points along each edge, no further apart than `step` in 1/Å.

    A spacing of 1.05 costs half as much and is about as dense as the 3³ mesh of the one-metal
    cells, but it put the best Ti cell at 200 GPa 0.9 eV per pair too high. At 0.75 the best
    Y and Zr cells there are still 0.4 eV too high. At 0.6 they are within 0.14 eV per pair of
    the finest mesh tried.
    """
    return tuple(max(1, math.ceil(2 * math.pi / edge / step)) for edge in p.edges)


def folded(n: int) -> str:
    """The n³ shifted mesh of the body-centred primitive cell, as points of the larger cell.

    For even n each point of the larger cell stands for exactly two of the primitive cell, so
    both cells must give the same energy per atom. This checks the cells and not the mesh.
    """
    if n % 2:
        raise ValueError("only an even mesh folds exactly")
    points = {
        tuple(m % n for m in (j + k + 1, i + k + 1, i + j + 1))
        for i in range(n)
        for j in range(n)
        for k in range(n)
    }
    assert len(points) == n**3 // 2
    lines = [" ".join(f"{m / n:.10f}" for m in q) + " 1" for q in sorted(points)]
    return f"K_POINTS crystal\n{len(lines)}\n" + "\n".join(lines) + "\n"


def rebuilt(structure: dict) -> Larger:
    """The structure behind a saved row of cell and positions."""
    cell, x = np.array(structure["cell"]), np.array(structure["positions"])
    symbols = structure["symbols"]
    hosts = tuple(s for s in symbols if s != "H")
    edges, pairs = np.diag(cell), x[len(hosts) :].reshape(-1, 2, 3)
    return Larger(
        hosts,
        round(float(np.linalg.norm(pairs[0, 1] - pairs[0, 0])), 4),
        float(np.prod(edges)),
        float(edges[2] / edges[0]),
        tuple(tuple(map(float, pair.mean(axis=0) / edges)) for pair in pairs),
        tuple(map(float, x[1] / edges)) if hosts else BODY,
    )
