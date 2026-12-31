"""Slide a cell downhill to its nearest minimum, with every D pair kept at its spacing.

The searches move a few numbers on a grid. Here the calculated forces and stress move
everything else as well: all six cell edges and angles, every metal atom, and the centre and
direction of each pair. Each pair is a rigid rod, so its spacing never changes.
"""

from __future__ import annotations

import numpy as np
from ase import Atoms
from scipy.optimize import minimize

from .cells import EV_A3_GPA


class Rods:
    """Free variables of a cell whose last 2n atoms are n rigid pairs."""

    def __init__(self, atoms: Atoms, pairs: int):
        self.symbols, self.pairs = atoms.get_chemical_symbols(), pairs
        self.metals = len(atoms) - 2 * pairs
        self.cell = atoms.cell.array.copy()
        x = atoms.positions[self.metals :].reshape(pairs, 2, 3)
        rods = x[:, 1] - x[:, 0]
        self.length = np.linalg.norm(rods, axis=1)
        middle = np.concatenate([atoms.positions[: self.metals], x.mean(axis=1)])
        # Unknowns in Å: the strain times a typical edge, the centres and the rod directions.
        self.scale = abs(np.linalg.det(self.cell)) ** (1 / 3)
        self.fractions = np.linalg.solve(self.cell.T, middle.T).T
        self.start = np.concatenate([np.zeros(9 + middle.size), rods.ravel()])

    def unpack(self, v):
        """Strain matrix, centres and unit rods for a vector of unknowns."""
        strain = np.eye(3) + v[:9].reshape(3, 3) / self.scale
        strain = (strain + strain.T) / 2  # a rotation of the whole cell costs nothing
        n = 9 + self.fractions.size
        moved = self.fractions @ self.cell + v[9:n].reshape(-1, 3)
        rods = v[n:].reshape(-1, 3)
        return strain, moved @ strain, rods / np.linalg.norm(rods, axis=1)[:, None]

    def atoms(self, v) -> Atoms:
        strain, middle, rods = self.unpack(v)
        half = rods * self.length[:, None] / 2
        x = np.stack([middle[self.metals :] - half, middle[self.metals :] + half], axis=1)
        positions = np.concatenate([middle[: self.metals], x.reshape(-1, 3)])
        return Atoms(self.symbols, positions=positions, cell=self.cell @ strain, pbc=True)

    def gradient(self, v, forces, stress, pressure):
        """Slope of E + PV from the forces in eV/Å and the stress tensor in eV/Å³."""
        strain, _, rods = self.unpack(v)
        a = self.atoms(v)
        volume = a.get_volume()
        f = np.asarray(forces, float)
        pair = f[self.metals :].reshape(-1, 2, 3)
        half = rods * self.length[:, None] / 2
        # Straining every atom would also stretch the rods. Take that part back out.
        virial = volume * np.asarray(stress, float) + np.einsum(
            "ni,nj->ij", half, pair[:, 1] - pair[:, 0]
        )
        virial += pressure * EV_A3_GPA * volume * np.eye(3)
        slope = np.linalg.solve(strain.T, virial)
        slope = (slope + slope.T) / 2 / self.scale
        centre = -np.concatenate([f[: self.metals], pair.sum(axis=1)]) @ strain.T
        n = 9 + self.fractions.size
        size = np.linalg.norm(v[n:].reshape(-1, 3), axis=1)[:, None]
        turn = -(pair[:, 1] - pair[:, 0]) * self.length[:, None] / 2
        turn -= rods * (turn * rods).sum(axis=1)[:, None]
        return np.concatenate([slope.ravel(), centre.ravel(), (turn / size).ravel()])


def relax(solve, atoms, pairs, pressure=0.0, *, steps=30, valid=lambda a: True):
    """Lowest enthalpy cell met on the way down, its enthalpy in eV and the enthalpy path.

    `solve` returns the energy, forces and stress of a cell. Only calculated energies count.
    """
    rods, path, best = Rods(atoms, pairs), [], [np.inf, atoms]

    def cost(v):
        a = rods.atoms(v)
        if not valid(a):
            raise StopIteration
        energy, forces, stress = solve(a)
        h = energy + pressure * EV_A3_GPA * a.get_volume()
        path.append(h)
        if h < best[0]:
            best[:] = h, a
        if len(path) >= steps:
            raise StopIteration
        return h, rods.gradient(v, forces, stress, pressure)

    try:
        minimize(cost, rods.start, jac=True, method="L-BFGS-B", options={"maxls": 6, "ftol": 1e-7})
    except StopIteration:
        pass
    return best[1], best[0], path
