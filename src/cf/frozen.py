"""Independent frozen phonon audit for the ideal fluorite prototype (optional PySCF)."""

from __future__ import annotations

import numpy as np
from scipy import constants as sc


def primitive(a: float, displacement: float):
    """Cartesian Å. Equal and opposite [100] shifts in an fcc primitive cell."""
    if not np.isfinite([a, displacement]).all() or a <= 0 or abs(displacement) >= a / 4:
        raise ValueError("invalid lattice or displacement")
    axes = 0.5 * a * (np.ones((3, 3)) - np.eye(3))
    shift = np.array([displacement, 0, 0])
    return axes, [
        ("Ti", np.zeros(3)),
        ("H", np.full(3, a / 4) + shift),
        ("H", np.full(3, 3 * a / 4) - shift),
    ]


def point(
    a: float,
    displacement: float,
    k: int,
    cutoff_ha: float,
    smear_ev: float = 0.2,
    verbose: int = 0,
    *,
    multigrid: bool = False,
) -> dict:
    from pyscf import __version__
    from pyscf.pbc import dft, gto, scf

    axes, atoms = primitive(a, displacement)
    ha_ev = sc.physical_constants["Hartree energy in eV"][0]
    if k < 1 or not np.isfinite([cutoff_ha, smear_ev]).all() or min(smear_ev, cutoff_ha) <= 0:
        raise ValueError("invalid numerical settings")
    cell = gto.M(
        a=axes,
        atom=atoms,
        basis="gth-dzvp-molopt-sr",
        pseudo="gth-pbe",
        unit="A",
        precision=1e-8,
        verbose=verbose,
        ke_cutoff=cutoff_ha,
        max_memory=4800,
    )
    mf = dft.KRKS(cell, kpts=cell.make_kpts([k] * 3), xc="PBE")
    if multigrid:
        mf = mf.multigrid_numint()
    mf = scf.addons.smearing_(mf, sigma=smear_ev / ha_ev, method="fermi")
    mf.conv_tol = 1e-9
    mf.max_cycle = 100
    mf.init_guess = "atom"
    mf.chkfile = None
    mf.kernel()
    if not mf.converged or not np.isfinite(mf.e_free):
        raise RuntimeError("SCF failed to converge")
    return {
        "lattice_a": a,
        "displacement_a": displacement,
        "k_grid": k,
        "cutoff_ha": cutoff_ha,
        "mesh": cell.mesh.tolist(),
        "multigrid": multigrid,
        "smear_ev": smear_ev,
        "pyscf": __version__,
        "energy_ev": float(mf.e_tot * ha_ev),
        "free_energy_ev": float(mf.e_free * ha_ev),
        "cycles": int(mf.cycles),
    }


def summarize(points: list[dict]) -> dict:
    """Estimate a Γ-mode curvature from matched free energies at 0, h and optionally 2h."""
    from .crystals import D_MASS_U

    if len(points) not in (2, 3):
        raise ValueError("supply two or three matched frozen-phonon points")
    settings = ("lattice_a", "k_grid", "cutoff_ha", "mesh", "multigrid", "smear_ev", "pyscf")
    for p in points:
        if not all(key in p for key in (*settings, "displacement_a", "free_energy_ev")):
            raise ValueError("incomplete frozen-phonon point")
        if any(p[key] != points[0][key] for key in settings):
            raise ValueError("use the same lattice and electronic settings at every displacement")
        primitive(p["lattice_a"], p["displacement_a"])
        if not np.isfinite(p["free_energy_ev"]):
            raise ValueError("free energies must be finite")
    x = [p["displacement_a"] for p in points]
    h = x[1]
    if x[0] != 0 or h <= 0 or (len(x) == 3 and not np.isclose(x[2], 2 * h, rtol=1e-12, atol=0)):
        raise ValueError("use displacements 0, h and optionally 2h in that order, with h > 0")

    # Cubic symmetry relates opposite displacements. The first omitted term in
    # the curvature is proportional to h², so Richardson removes the quartic.
    f0 = points[0]["free_energy_ev"]
    estimates = [2.0 * (p["free_energy_ev"] - f0) / p["displacement_a"] ** 2 for p in points[1:]]
    curvature = estimates[0] if len(x) == 2 else (4 * estimates[0] - estimates[1]) / 3
    mass_u = 2.0 * D_MASS_U  # both D sites move by |h| per primitive cell
    omega2 = curvature * sc.eV / sc.angstrom**2 / (mass_u * sc.atomic_mass)
    if not np.isfinite(omega2):
        raise ValueError("nonfinite squared frequency")
    return {
        "points": points,
        "step_a": h,
        "richardson": len(x) == 3,
        "finite_difference_curvatures_ev_a2": estimates,
        "curvature_ev_a2": curvature,
        "mode_mass_u": mass_u,
        "omega_squared_s2": omega2,
        "quantum_mev": float(1e3 * sc.hbar * np.sqrt(omega2) / sc.eV) if omega2 > 0 else None,
    }
