"""Geometrically compatible relative motion on a periodic deuterium sublattice."""

from __future__ import annotations

from itertools import product
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from .crystals import Crystal, Shell, shells
from .study import Plan, save_csv, save_json, structure_set


def compatibility(c: Crystal, shell: Shell, q) -> np.ndarray:
    """B(q) maps site displacements into first-order bond extensions.

    Cell-periodic convention: u_i(R) = exp(2πi q·R) u_i, with integer R.
    Columns are xyz triples in ascending D atom index. q is in the reciprocal
    basis of the supplied conventional cell. A periodic self-bond contributes
    to the same columns twice.
    """
    q = np.asarray(q, dtype=float)
    if q.shape != (3,) or not np.isfinite(q).all() or not shell.bonds:
        raise ValueError("supply finite reciprocal coordinates and a populated shell")
    atoms = np.flatnonzero(c.atoms.numbers == 1)
    idx = {a: i for i, a in enumerate(atoms)}
    b = np.zeros((len(shell.bonds), len(atoms), 3), complex)
    for n, bond in enumerate(shell.bonds):
        vec = np.array(bond.vector_a)
        axis = vec / np.linalg.norm(vec)
        b[n, idx[bond.i]] -= axis
        b[n, idx[bond.j]] += axis * np.exp(2j * np.pi * (q @ bond.shift))
    return b.reshape(len(b), -1)


def ceiling(c: Crystal, shell: Shell) -> float:
    """All-q RMS extension per RMS site displacement, bounded by site dyad sums."""
    tensors = np.zeros((len(c.atoms), 3, 3))
    for bond in shell.bonds:
        v = np.asarray(bond.vector_a)
        dyad = np.outer(v, v) / (v @ v)
        tensors[bond.i] += dyad
        tensors[bond.j] += dyad
    return float(
        np.sqrt(2 * np.linalg.eigvalsh(tensors).max() * c.deuteron_count / len(shell.bonds))
    )


def optimize(c: Crystal, mesh: int = 6):
    """Search a commensurate grid for the largest compatible RMS stretch.

    Polarizations are free variables. No force constants are inferred.
    """
    if type(mesh) is not int or not 1 <= mesh <= 32:
        raise ValueError("mesh needs an integer from 1 to 32")
    first = shells(c)[0]
    norm = (c.deuteron_count / len(first.bonds)) ** 0.5
    rows = []
    highest = -1.0
    for ijk in product(range(mesh), repeat=3):
        q = np.array(ijk, dtype=float) / mesh
        B = compatibility(c, first, q)
        _, singular, vh = np.linalg.svd(B, full_matrices=False)
        score = norm * singular[0]
        rows.append(dict(material=c.name, q1=q[0], q2=q[1], q3=q[2], rms_ratio=score))
        if score > highest + 1.0e-12:
            highest = score
            best_q = q
            # One representative of a possibly degenerate maximizing subspace.
            polarization = vh[0].conj() * np.sqrt(c.deuteron_count)
            polarization *= np.exp(-1j * np.angle(polarization[np.argmax(abs(polarization))]))
            multiplicity = int(np.sum(np.isclose(singular, singular[0], rtol=1.0e-9, atol=1.0e-12)))
    sites = np.flatnonzero(c.atoms.numbers == 1)
    uniform = compatibility(c, first, [0, 0, 0]) @ np.tile(np.eye(3), (len(sites), 1))
    best = dict(
        material=c.name,
        distance_a=first.distance_a,
        mesh=mesh,
        sites=sites.tolist(),
        positions_frac=c.atoms.get_scaled_positions()[sites].tolist(),
        cell_a=c.atoms.cell.array.tolist(),
        pairs_cell=len(first.bonds),
        uniform_translation_max_stretch=float(np.max(abs(uniform))),
        gamma_max_rms_ratio=rows[0]["rms_ratio"],
        max_rms_ratio=float(highest),
        all_q_upper_bound=ceiling(c, first),
        q=best_q.tolist(),
        degeneracy=multiplicity,
        polarization_real=polarization.real.reshape(-1, 3).tolist(),
        polarization_imag=polarization.imag.reshape(-1, 3).tolist(),
    )
    return best, rows


def survey(directory, mesh=6):
    """Save q-resolved nearest-shell geometric constraints for each candidate."""
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    rows, leaders = [], []
    with threadpool_limits(limits=1):
        for crystal in structure_set(Plan()):
            best, sample = optimize(crystal, mesh)
            leaders.append(best)
            rows.extend(sample)
    save_csv(out / "waves.csv", rows)
    data = {
        "scope": "Geometric RMS displacement ratios only. No dispersion, force, or rate inference.",
        "structures": leaders,
    }
    save_json(out / "waves.json", data)
    return [
        {
            "material": b["material"],
            "max_rms_ratio": b["max_rms_ratio"],
            "all_q_upper_bound": b["all_q_upper_bound"],
        }
        for b in leaders
    ]
