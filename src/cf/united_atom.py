"""Two-electron PBE control using a single basis as the nuclei coalesce.

Only the electronic energy is returned. Off-center Coulomb attractions remain
well-defined at zero separation. No D–D repulsion enters the electronic solve.
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_legendre, gamma, gammainc, gammaincc, roots_legendre

from . import qe
from .study import save_json

RADII_A = (
    0.0,
    1e-8,
    1e-5,
    1e-4,
    0.001,
    0.005,
    0.01,
    0.025,
    0.05,
    0.075,
    0.10,
    0.125,
    0.15,
    0.175,
    0.20,
    0.40,
    0.60,
)


@dataclass(frozen=True)
class Basis:
    lmax: int
    ratio: float
    angular_cutoff: float
    radial_nodes: int
    polar_nodes: int

    def __post_init__(self):
        if not (0 <= self.lmax <= 10 and self.lmax % 2 == 0 and 1 < self.ratio < math.inf):
            raise ValueError("unsupported midpoint expansion")
        if not 0 < self.angular_cutoff < math.inf:
            raise ValueError("expected a positive finite angular exponent cutoff")

    def molecule(self):
        from pyscf import gto

        shells = []
        for ell in range(0, self.lmax + 1, 2):
            alpha = 0.045 if ell == 0 else 0.07 * ell
            while alpha < (3.0e6 if ell == 0 else self.angular_cutoff):
                shells.append([ell, [alpha, 1.0]])
                alpha *= self.ratio
        # He supplies a single expansion center and two electrons. The
        # attraction matrix below is built explicitly for the split charges.
        return gto.M(atom="He 0 0 0", basis=shells, verbose=0)


BASIC = Basis(8, 2.2, 5000, 330, 52)
EXTENDED = Basis(10, 1.9, 11000, 390, 68)
CONTROL = Basis(2, 2.2, 5000, 330, 52)


def _radial_potential(radius, power, exponent, degree):
    """Coulomb multipole of r**power exp(-exponent*r²), before angular factors."""
    b = (power + degree + 3) / 2
    d = (power - degree + 2) / 2
    u = exponent * radius**2
    inside = gamma(b) * gammainc(b, u) / (2 * exponent**b * radius ** (degree + 1))
    outside = gamma(d) * gammaincc(d, u) * radius**degree / (2 * exponent**d)
    return inside + outside


def _grid(basis, ell, alpha):
    # Gauss-Legendre in log(r/bohr) and cos(theta), exact azimuthal integral.
    x, wr = roots_legendre(basis.radial_nodes)
    r = np.exp(11 * x - 7)
    z, wz = roots_legendre(basis.polar_nodes)
    wz *= 2 * np.pi
    weights = np.outer(11 * wr * r**3, wz).ravel()
    degree = np.arange(0, 2 * basis.lmax + 1, 2)[:, None]
    harmonics = np.sqrt((2 * degree + 1) / (4 * np.pi)) * eval_legendre(degree, z)
    angular = harmonics[ell // 2]
    lower = eval_legendre(np.maximum(0, ell[:, None] - 1), z)
    polar = (
        ell[:, None]
        * (z * angular - np.sqrt((2 * ell[:, None] + 1) / (4 * np.pi)) * lower)
        / np.sqrt(1 - z * z)
    )
    norm = np.sqrt(2 * (2 * alpha) ** (ell + 1.5) / gamma(ell + 1.5))
    radial = norm * r[:, None] ** ell * np.exp(-alpha * r[:, None] ** 2)

    def product(f, y):
        return np.einsum("ri,iz->rzi", f, y).reshape(-1, len(ell))

    ao = product(radial, angular)
    dr = product(radial * (ell / r[:, None] - 2 * alpha * r[:, None]), angular)
    dt = product(radial / r[:, None], polar)

    # Each pair of Gaussians has a finite spherical expansion. Store the
    # radial Poisson integral of each allowed component for all SCF steps.
    kernels = []
    i, j = np.tril_indices(len(ell))
    for k, y in zip(degree.ravel(), harmonics, strict=True):
        keep = (abs(ell[i] - ell[j]) <= k) & (k <= ell[i] + ell[j])
        a, b = i[keep], j[keep]
        gaunt = (angular[a] * angular[b]) @ (wz * y)
        charge = norm[a] * norm[b] * np.where(a == b, 2.0, 4.0)  # spin and pair symmetry
        v = _radial_potential(r, (ell[a] + ell[b])[:, None], (alpha[a] + alpha[b])[:, None], k)
        kernels.append((a, b, v * (4 * np.pi / (2 * k + 1) * gaunt * charge)[:, None], y))

    def hartree(c):
        return sum(np.outer((c[a] * c[b]) @ v, y) for a, b, v, y in kernels).ravel()

    return weights, ao, dr, dt, hartree


def _core(mol, r_a, indices):
    """Kinetic energy plus the exact point attractions in the chosen basis."""
    from pyscf.data.nist import BOHR

    h = mol.intor_symmetric("int1e_kin")[indices]
    for sign in (-1, 1):
        with mol.with_rinv_origin((0.0, 0.0, sign * r_a / (2 * BOHR))):
            h -= mol.intor_symmetric("int1e_rinv")[indices]
    return h


def _solver(basis):
    from pyscf.data.nist import BOHR
    from pyscf.dft import libxc

    mol = basis.molecule()
    ell = np.array([mol.bas_angular(i) for i in range(mol.nbas)])
    alpha = np.array([mol.bas_exp(i)[0] for i in range(mol.nbas)])
    # Only the even, m=0 subspace enters the closed-shell ground orbital.
    idx = mol.ao_loc_nr()[:-1] + ell
    indices = np.ix_(idx, idx)
    overlap = mol.intor_symmetric("int1e_ovlp")[indices]
    smallest = float(np.linalg.eigvalsh(overlap)[0])
    weights, ao, dr, dt, hartree = _grid(basis, ell, alpha)
    grid_error = float(np.max(abs(ao.T @ (weights[:, None] * ao) - overlap)))
    if not (smallest > 1e-7 and grid_error < 1e-9):
        raise ArithmeticError("check midpoint basis or quadrature")
    transform = np.linalg.inv(np.linalg.cholesky(overlap).T)

    def derivative(c, r_a):
        # The ± charge centers have opposite gradients. Their ±1/2 chain
        # factors combine to one. Integration by parts gives -4 times the
        # orbital-gradient integral for the doubly occupied orbital.
        if r_a == 0:
            return 0.0
        with mol.with_rinv_origin((0.0, 0.0, r_a / (2 * BOHR))):
            gradient = mol.intor("int1e_iprinv", comp=3)[2][indices]
        return float(-4 * c @ gradient @ c * qe.HA_EV / BOHR)

    def lowest(fock):
        ortho = transform.T @ fock @ transform
        return eigh(ortho, subset_by_index=[0, 0])[1][:, 0]

    def point(r_a):
        h = _core(mol, r_a, indices)
        orbital = lowest(h)
        previous = math.inf
        for iteration in range(1, 61):
            c = transform @ orbital
            phi = ao @ c
            rho = 2 * phi**2
            grad_r = 4 * phi * (dr @ c)
            grad_t = 4 * phi * (dt @ c)
            density = np.array([rho, grad_r, grad_t, np.zeros_like(phi)])
            exc, (vr, vs), _, _ = libxc.eval_xc("PBE", density, deriv=1)
            vh = hartree(c)
            energy = float(2 * c @ h @ c + (weights * rho) @ (exc + 0.5 * vh))
            # The GGA derivative multiplies the gradient of each AO product.
            local = ao.T @ ((weights * (vh + vr))[:, None] * ao)
            gradient = ao.T @ (
                (weights * 2 * vs * grad_r)[:, None] * dr
                + (weights * 2 * vs * grad_t)[:, None] * dt
            )
            nxt = lowest(h + local + gradient + gradient.T)
            if nxt @ orbital < 0:
                nxt = -nxt
            change = float(np.linalg.norm(nxt - orbital))
            step = abs(energy - previous)
            if change < 1e-8 and step < 1e-12 and abs(weights @ rho - 2) < 1e-9:
                return dict(
                    r_a=r_a,
                    electronic_ha=energy,
                    d_electronic_ev_a=derivative(c, r_a),
                    midpoint_e_bohr3=float(
                        2 * ((2 * alpha[ell == 0] / np.pi) ** 0.75 @ c[ell == 0]) ** 2
                    ),
                    steps=iteration,
                    orbital_change=change,
                    step_ha=step,
                    integrated_e=float(weights @ rho),
                )
            previous = energy
            orbital = 0.7 * nxt + 0.3 * orbital
            orbital /= np.linalg.norm(orbital)
        raise ArithmeticError(f"unconverged midpoint calculation at {r_a} Å")

    return point, dict(**asdict(basis), size=len(idx), min_overlap=smallest, grid_error=grid_error)


def solve(radii_a, *, extended=False):
    """Return independent vacuum electronic energies in hartree."""
    radii = list(map(float, radii_a))
    if not radii or not all(0 <= r <= 0.60 for r in radii):
        raise ValueError("use separations from zero through 0.60 Å")
    point, _ = _solver(EXTENDED if extended else BASIC)
    return [point(r) for r in radii]


def _conventional(r_a):
    """Independent PySCF RKS check using all m values and a different grid."""
    from pyscf import dft, gto

    if r_a == 0:
        shells = [[0, [0.03 * 1.75**i, 1.0]] for i in range(36)]
        mol = gto.M(atom="He 0 0 0", basis=shells, verbose=0)
    else:
        mol = CONTROL.molecule()
    mf = dft.RKS(mol, xc="PBE")
    if r_a:
        h = _core(mol, r_a, np.s_[:, :])
        mf.get_hcore = lambda *args: h
    mf.grids.level = 7
    mf.conv_tol = 1e-12
    mf.chkfile = None
    energy = float(mf.kernel())
    if not mf.converged or not math.isfinite(energy):
        raise ArithmeticError("PySCF control failed")
    return dict(r_a=r_a, electronic_ha=energy, steps=mf.cycles, size=mol.nao, grid_level=7)


def generate(folder):
    import pyscf
    from pyscf import dft
    from pyscf.data.nist import BOHR

    def table(basis, radii):
        point, info = _solver(basis)
        return info, [point(r) for r in radii]

    settings, rows = table(EXTENDED, RADII_A)
    basic, check = table(BASIC, RADII_A)
    control, small = table(CONTROL, [0.20])
    out = Path(folder)
    out.mkdir(exist_ok=True, parents=True)
    save_json(
        out / "check.json",
        dict(
            pyscf_version=pyscf.__version__,
            libxc_version=dft.libxc.__version__,
            bohr_a=BOHR,
            hartree_ev=qe.HA_EV,
            xc="PBE",
            electrons=2,
            settings=settings,
            samples=rows,
            basic=basic,
            basic_samples=check,
            control=control,
            control_sample=small[0],
            full_control=_conventional(0.20),
            helium=_conventional(0.0),
        ),
    )


if __name__ == "__main__":
    import argparse

    from threadpoolctl import threadpool_limits

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    with threadpool_limits(limits=1):
        generate(parser.parse_args().out)
