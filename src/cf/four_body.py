"""Microscopic Jπ=0+ transfer calculation and finite-radius boundary data."""

import math
from dataclasses import dataclass
from itertools import combinations, combinations_with_replacement

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import gamma, iv, kv
from scipy.stats import qmc

from . import pionless as nn

# Channel order: dd, triton + proton, helion + neutron.
MASS = np.array([1.0, 0.75, 0.75])
KAPPA = nn.KIN / MASS
CHARGE = np.array([nn.COULOMB, nn.COULOMB, 0.0])


def _intrinsic(d, t, h):
    # Products are normalized internally under A2 or A3. A4 contributes
    # a further 1/3 or 1/4 for separated identical or distinct clusters.
    q = np.array([[1, -1, 0, 0], [0, 0, 1, -1], [1, 1, -1, -1]], float) / np.array(
        [[math.sqrt(2)], [math.sqrt(2)], [2]]
    )
    rot = q @ nn.jacobi(4).T
    dd = []
    for i, j in combinations_with_replacement(range(len(d.coeff)), 2):
        amp = math.sqrt(3) * d.coeff[i] * d.coeff[j] * (1 if i == j else 2)
        dd.append((np.diag([d.widths[i, 0, 0], d.widths[j, 0, 0]]), 5, amp))
    yield dd, rot
    for cluster in (t, h):
        yield list(zip(cluster.widths, cluster.labels, 2 * cluster.coeff, strict=True)), np.eye(3)


def _distortions(count, seed):
    """Compact four-particle configurations with independent pair correlations."""
    if not count:
        return
    p = qmc.Sobol(7, seed=seed).random_base2(int(math.ceil(math.log2(count))))[:count]
    t = nn.jacobi(4)
    d = np.array([t[:, i] - t[:, j] for i, j in combinations(range(4), 2)])
    for row in p:
        w = np.exp(np.log(0.025) + row[:6] * math.log(90))
        a = (d.T * w) @ d
        yield a, 4 + int(row[6] > 0.5)


@dataclass
class Space:
    norm: np.ndarray
    ham: np.ndarray
    thresholds: np.ndarray
    widths: np.ndarray
    bindings: np.ndarray


def space(nd=9, nt=5, nr=14, compact=300, seed=13, largest=14.0):
    d = nn.deuteron(nd)
    t = nn.trinucleon(nt)
    h = nn.trinucleon(nt, True)
    thresholds = np.array([2 * d.energy, t.energy, h.energy])
    # The physical radial factors are exp(-width * R²/2).
    widths = 1 / np.geomspace(0.60, largest, nr) ** 2
    base = []
    labels = []
    blocks = []
    for channel, (intrinsic, rot) in enumerate(_intrinsic(d, t, h)):
        for width in widths:
            col = []
            for block, spin, amp in intrinsic:
                a = np.zeros((3, 3))
                a[:2, :2] = block
                a[2, 2] = width / MASS[channel]
                base.append(rot.T @ a @ rot)
                labels.append(spin)
                col.append(amp)
            blocks.append(col)
    prim = len(base)
    for a, spin in _distortions(compact, seed):
        base.append(a)
        labels.append(spin)
    norm, ham = nn.matrices(base, labels)
    # Contract both sides of each asymptotic product with its internal eigenvector.
    x = np.zeros((prim, 3 * nr))
    start = 0
    for i, col in enumerate(blocks):
        x[start : start + len(col), i] = col
        start += len(col)

    def contract(m):
        sub = m[:prim, :prim] @ x
        cross = m[prim:, :prim] @ x
        return np.block([[x.T @ sub, cross.T], [cross, m[prim:, prim:]]])

    return Space(
        contract(norm), contract(ham), thresholds, widths, -np.array([d.energy, t.energy, h.energy])
    )


def _direct(widths):
    """Analytic full-space norm, weak kinetic and Coulomb matrices."""
    a = widths[:, None]
    b = widths[None, :]
    z = (a + b) / 2
    c = math.sqrt(4 * math.pi) * (widths / math.pi) ** 0.75

    def moment(n):
        v = (n + 1) / 2
        return np.outer(c, c) * gamma(v) / (2 * z**v)

    norm = moment(2)
    kinetic = moment(0) - (a + b) * norm + a * b * moment(4)
    return norm, kinetic, moment(1)


@dataclass
class Surface:
    poles: np.ndarray
    residues: np.ndarray
    release: np.ndarray
    radius: float
    min_norm: float
    rank: int

    def derivative(self, energy):
        """Map vector of reduced surface values to κ times outward derivatives."""
        energy = np.asarray(energy, dtype=float)
        g = (self.residues / (self.poles - energy[..., None, None])) @ self.residues.T
        return np.linalg.inv(g)

    def react(self, energy):
        d = self.derivative(energy)
        out = outgoing(self.radius, np.asarray(energy)[..., None] + self.release)
        mat = d[..., 1:, 1:] - (KAPPA[1:] * out)[..., None, :] * np.eye(2)
        amp = np.linalg.solve(mat, -d[..., 1:, :1])[..., 0]
        L = (d[..., 0, 0] + np.sum(d[..., 0, 1:] * amp, axis=-1)) / KAPPA[0]
        beta = KAPPA[1:] / KAPPA[0] * out.imag * abs(amp) ** 2
        if not np.allclose(-L.imag, beta.sum(axis=-1), rtol=1e-8, atol=1e-14) or np.any(beta <= 0):
            raise ArithmeticError("channel flux is not conserved")
        return L, beta, amp


def _project(widths, radius, num, width, rcond):
    """Free radial Galerkin matrices and the local projection onto cluster products."""
    from numpy.polynomial.legendre import legvander
    from scipy.special import roots_legendre

    x, w = roots_legendre(max(192, 2 * num))
    r = (x + 1) * (radius / 2)
    w *= radius / 2
    polys = legvander(x, num)
    # P_i + P_(i+1) vanishes at the origin, but has a free surface value.
    b = polys[:, 1:] + polys[:, :-1]
    db = np.cumsum(polys[:, :-1] * (2 * np.arange(num) + 1), axis=1) * 2 / radius
    scale = np.sqrt(w @ b**2)
    b /= scale
    db /= scale
    norm = (b.T * w) @ b
    kinetic = (db.T * w) @ db
    coul = (b.T * (w / r)) @ b
    g = (
        np.sqrt(4 * np.pi)
        * (widths[:, None] / np.pi) ** 0.75
        * r
        * np.exp(-widths[:, None] * r * r / 2)
    )
    # Weight the region where exchange and rearrangement act. Direct motion
    # out to the matching surface is represented in the polynomial space.
    root = np.sqrt(w * np.exp(-0.5 * (r / width) ** 2))
    x, _, rank, _ = np.linalg.lstsq((g * root).T, b * root[:, None], rcond=rcond)
    return norm, kinetic, coul, 2 / scale, x, rank


def surface(model, radius=40.0, *, num=72, width=7.0, rcond=1.0e-7, tol=1.0e-11):
    """Construct the real symmetric interior R matrix, relative to the dd threshold."""
    from scipy.linalg import block_diag

    if not (radius > 0 and num > 2 and width > 0 and 0 < tol < 1 and 0 < rcond < 1):
        raise ValueError("invalid channel radius, basis, cutoff or projection width")
    n = model.norm.copy()
    h = model.ham - model.thresholds[0] * n
    offsets = model.thresholds - model.thresholds[0]
    # First remove only the exactly known free channels in infinite space.
    norm, kin, coul = _direct(model.widths)
    size = len(norm)
    for i in range(3):
        p = slice(i * size, (i + 1) * size)
        n[p, p] -= norm
        h[p, p] -= KAPPA[i] * kin + CHARGE[i] * coul + offsets[i] * norm
    norm, kin, coul, edge, x, rank = _project(model.widths, radius, num, width, rcond)
    # Apply the same map to both legs of the residual interaction kernels.
    # Keep the compact configurations unchanged.
    xx = block_diag(x, x, x, np.eye(len(n) - 3 * size))
    n = xx.T @ n @ xx
    h = xx.T @ h @ xx
    u = np.zeros((len(n), 3))
    for i in range(3):
        p = slice(i * num, (i + 1) * num)
        n[p, p] += norm
        h[p, p] += KAPPA[i] * kin + CHARGE[i] * coul + offsets[i] * norm
        u[p, i] = edge
    eig, v = eigh((n + n.T) * 0.5)
    if eig[0] < -1e-9 * eig[-1]:
        raise ArithmeticError("negative norm mode in projected channel space")
    keep = eig > tol * eig[-1]
    x = v[:, keep] / np.sqrt(eig[keep])
    poles, w = eigh(x.T @ ((h + h.T) * 0.5) @ x)
    return Surface(poles, u.T @ x @ w, -offsets[1:], radius, eig[0], int(rank))


def outgoing(r, energies):
    """Outgoing logarithmic derivatives in open p+t and n+h channels, in fm⁻¹."""
    energies = np.asarray(energies)
    if energies.shape[-1:] != (2,) or not np.isfinite(energies).all() or np.any(energies <= 0):
        raise ValueError("expected two open reaction channels")
    k, kn = np.sqrt(energies.reshape((-1, 2)) / KAPPA[1:]).T
    b = CHARGE[1] / KAPPA[1]
    # Riccati expansion for L'+L²=b/r-k², propagated inwards from large r.
    far = max(100.0, 40 / min(k), r + 10)
    c = [1j * k, b / (2j * k)]
    for n in range(2, 13):
        c.append(((n - 1) * c[-1] - sum(c[j] * c[n - j] for j in range(1, n))) / (2j * k))
    init = sum(c[j] / far**j for j in range(len(c)))
    ode = solve_ivp(
        lambda x, L: b / x - k**2 - L**2,
        (far, r),
        init,
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
    )
    if not ode.success:
        raise ArithmeticError(ode.message)
    return np.column_stack([ode.y[:, -1], 1j * kn]).reshape(energies.shape)


def threshold(s):
    """Coulomb-modified scattering length and singlet contribution to unpolarized S."""
    L, beta, _ = s.react(0.0)
    b = CHARGE[0] / KAPPA[0]
    x = 2 * math.sqrt(b * s.radius)
    g = x * kv(1, x)
    dg = -2 * b * kv(0, x)
    f = x * iv(1, x) / (2 * b)
    df = iv(0, x)
    a = (df - L * f) / (dg - L * g)
    loss = beta / abs(dg - L * g) ** 2
    if not np.isclose(-a.imag, loss.sum(), rtol=1e-8, atol=1e-12):
        raise ArithmeticError("inconsistent threshold loss")
    # keV barn. The identical-particle incident beam convention includes 2/9.
    return a, 10 * (8 * math.pi**2 / 9) * nn.COULOMB * loss


# The nuclear interaction is common to all cells. Only the matching energy
# and exterior amplitudes are crystal dependent.
MODELS = {
    "primary": (10, 6, 22, 850, 13, 12.0),
    "reduced": (9, 6, 20, 500, 13, 12.0),
    "other_seed": (9, 6, 20, 480, 37, 11.0),
    "short": (8, 5, 16, 250, 13, 8.0),
    "coarse": (9, 5, 21, 360, 13, 13.0),
}
CHECKS = {
    "primary": {},
    "r32": {"radius": 32.0},
    "r48": {"radius": 48.0},
    "w6": {"width": 6.0},
    "w8": {"width": 8.0},
    "degree58": {"num": 58},
    "degree90": {"num": 90},
    "norm_cut": {"tol": 1.0e-10},
}


def generate(out, models=None):
    """Rebuild the microscopic calculation, optionally using precalculated matrix elements."""
    from pathlib import Path

    from threadpoolctl import threadpool_limits

    from . import study

    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = []
    with threadpool_limits(limits=1):
        for name, settings in MODELS.items():
            model = space(*settings) if models is None else models[name]
            checks = CHECKS if name == "primary" else {name: {}}
            for label, options in checks.items():
                s = surface(model, **options)
                a, branches = threshold(s)
                L, beta, _ = s.react(0.0)
                if not 0 < L.real or not np.isfinite(a):
                    raise ArithmeticError("invalid threshold boundary")
                p, q, r, m, seed, largest = settings
                rows.append(
                    dict(
                        case=label,
                        deuteron_size=p,
                        three_body_grid=q,
                        radial_size=r,
                        compact=m,
                        seed=seed,
                        largest_fm=largest,
                        radius_fm=s.radius,
                        degree=options.get("num", 72),
                        width_fm=options.get("width", 7.0),
                        norm_cut=options.get("tol", 1.0e-11),
                        projection_rank=s.rank,
                        retained=len(s.poles),
                        min_norm=s.min_norm,
                        d_mev=model.bindings[0],
                        t_mev=model.bindings[1],
                        he3_mev=model.bindings[2],
                        he4_mev=-s.poles[0] - model.thresholds[0],
                        qp_mev=s.release[0],
                        qn_mev=s.release[1],
                        a_real_fm=a.real,
                        a_imag_fm=a.imag,
                        sp_kev_b=branches[0],
                        sn_kev_b=branches[1],
                        real_L_fm_inv=L.real,
                        loss_p_fm_inv=beta[0],
                        loss_n_fm_inv=beta[1],
                        flux_residual_fm_inv=abs(L.imag + sum(beta)),
                    )
                )
                np.savez_compressed(out / f"{label}.npz", **vars(s))
    study.save_csv(out / "convergence.csv", rows)
    return rows


def load(path):
    with np.load(path, allow_pickle=False) as archive:
        s = Surface(**{k: (a.item() if a.ndim == 0 else a) for k, a in archive.items()})
    if not (
        s.poles.ndim == 1
        and s.residues.shape == (3, len(s.poles))
        and s.release.shape == (2,)
        and np.all(s.release > 0)
        and np.all(np.diff(s.poles) > 0)
        and np.isfinite(s.residues).all()
        and np.isfinite(s.poles).all()
        and s.radius > 0
    ):
        raise ValueError("invalid nuclear archive")
    return s


def main(argv=None):
    import argparse
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("run/nuclear/scattering"))
    args = parser.parse_args(argv)
    for row in generate(args.out):
        print(row["case"], row["a_real_fm"], row["a_imag_fm"])


if __name__ == "__main__":
    main()
