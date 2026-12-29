"""Nonperturbative projected four-body D–D scattering with a fitted tensor interaction."""

from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, eigh

from . import coupled_basis as cb
from . import coupled_clusters
from . import four_body as fb
from . import tensor_basis as tb
from . import tensor_radial as radial

# Each (orbital angular momentum,total spin) holds the channel order in tb.CHANNELS.
SECTORS = {0: ((0, 0), (2, 2)), 2: ((0, 2), (2, 0), (2, 1), (2, 2))}
PRODUCTS = {0: [1, 2], 2: [2, 3, 4, 5]}


@lru_cache(maxsize=12)
def _outgoing(j, radius, shape, raw):
    """Basis scans at fixed thresholds have identical free outgoing waves."""
    energies = np.frombuffer(raw, dtype=np.float64).reshape(shape)
    return (fb.outgoing if j == 0 else radial.outgoing)(radius, energies)


@dataclass
class Surface:
    J: int
    radius: float
    release: np.ndarray
    poles: np.ndarray
    edge: np.ndarray
    fixed: bool = False
    spinor: bool = False

    def __post_init__(self):
        self.channels = np.array([c for _, s in SECTORS[self.J] for c in tb.CHANNELS[s]])
        if self.fixed:
            # Same S–D space as the previous Born solver, omitting ⁵D_J.
            self.channels = self.channels[:-1]
        if self.spinor and self.fixed:
            raise ValueError("incompatible channel conventions")
        if self.spinor:
            # Incoming S wave, and two or four inelastic channels. Relative
            # dd D waves enter only through square-integrable distortions.
            self.channels = np.array([0, 1, 2] if self.J == 0 else [0, 1, 2, 1, 2])
            self.products = list(range(1, len(self.channels)))
        else:
            self.products = PRODUCTS[self.J]
        if (
            not np.isfinite(self.radius)
            or self.radius <= 0
            or self.release.shape != (2,)
            or not np.isfinite(self.release).all()
            or np.any(self.release <= 0)
            or self.poles.ndim != 1
            or not self.poles.size
            or not np.all(np.diff(self.poles) > 0)
            or self.edge.shape != (len(self.channels), len(self.poles))
            or not np.isfinite(self.poles).all()
            or not np.isfinite(self.edge).all()
        ):
            raise ValueError("invalid coupled surface")

    def derivative(self, energy):
        e = np.asarray(energy, float)
        if not e.size or not np.isfinite(e).all() or np.any(e < 0):
            raise ValueError("expected nonnegative center-of-mass energies")
        g = (self.edge / (self.poles - e[..., None, None])) @ self.edge.T
        return np.linalg.inv(g)

    def react(self, energy):
        """Entrance derivative and partial currents for unit entrance surface value."""
        e = np.asarray(energy, float)
        if np.any(e > 1.0e-3):
            raise ValueError("coupled surface validated only to 1 keV")
        d = self.derivative(e)
        energies = np.asarray(e[..., None] + self.release, dtype=np.float64)
        slope = _outgoing(self.J, self.radius, energies.shape, energies.tobytes())
        out = np.zeros(e.shape + (len(self.channels),), complex)
        if len(self.channels) > 1 + len(self.products):
            # In the earlier projections retain dd D waves for distortion
            # and neglect their exponentially small elastic transmission.
            out[..., :] = np.asarray(radial.dd_slope(self.radius, e))[..., None]
        out[..., self.products] = np.tile(slope, len(self.products) // 2)
        B = out[..., 1:] * fb.KAPPA[self.channels[1:]]
        interior = d[..., 1:, 1:] - B[..., None, :] * np.eye(len(self.channels) - 1)
        b = np.linalg.solve(interior, -d[..., 1:, :1])[..., 0]
        L = (d[..., 0, 0] + np.sum(d[..., 0, 1:] * b, axis=-1)) / fb.KAPPA[0]
        amp = b[..., np.array(self.products) - 1]
        beta = abs(amp) ** 2 * out[..., self.products].imag * (fb.KAPPA[1] / fb.KAPPA[0])
        if not np.allclose(beta.sum(axis=-1), -L.imag, rtol=2.0e-9, atol=1.0e-16):
            raise ArithmeticError("outgoing current and elastic loss disagree")
        return L, beta, amp


@dataclass
class Model:
    clusters: coupled_clusters.Clusters
    widths: np.ndarray
    diagonal: dict
    sd: dict
    dd: dict
    hyper: dict | None = None


def contract(settings, raw, fit, index, hyper=None):
    """Contract each primitive with the normalized scalar part of the updated cluster."""
    c = coupled_clusters.clusters(fit, *settings[:2])
    widths, b = cb.geometry(settings, c.intrinsic)
    central, sd, dd = raw

    def project(i, m, j):
        return (b[i].contraction.T @ m) @ b[j].contraction

    diagonal = {}
    for key, (n, h, t, v) in central.items():
        s = key[1]
        diagonal[key] = project(s, n, s), project(s, h + fit.central * t + c.force * v, s)

    def tensor(blocks):
        return {(i, j): fit.strength * project(i, m[index], j) for (i, j), m in blocks.items()}

    extra = (
        None
        if hyper is None
        else {
            (ell, spin): np.array([project(spin, x, spin) for x in mat])
            for (ell, spin), mat in hyper.items()
        }
    )
    return Model(c, widths, diagonal, tensor(sd), tensor(dd), extra)


@dataclass
class Block:
    ham: np.ndarray
    edge: np.ndarray
    transform: np.ndarray
    rank: int
    min_norm: float


def _symmetric(a):
    return (a + a.T) * 0.5


def _power(n, p):
    vals, v = eigh(_symmetric(n))
    if vals[0] <= 1.0e-12 * vals[-1]:
        raise ArithmeticError("singular open-channel metric")
    return (v * vals**p) @ v.T


def _sector(model, key, radius, num, width, rcond, tol, matching):
    ell, s = key
    channels = tb.CHANNELS[s]
    n, h = model.diagonal[key]
    n, h = n.copy(), h.copy()
    size = len(model.widths)
    c = model.clusters
    intrinsic = c.projected
    ref = c.thresholds[0]
    direct = radial.direct(model.widths, channels[0], ell)
    norm, kin, coul, edge, x, rank = radial.project(
        radius, model.widths, channels[0], ell, num, width, rcond
    )
    # Whiten the free radial basis before orthogonalizing the channel space.
    a = _power(norm, -0.5)
    x = x @ a
    edge = edge @ a
    kin, coul = a.T @ kin @ a, a.T @ coul @ a
    for i, ch in enumerate(channels):
        p = slice(i * size, (i + 1) * size)
        n[p, p] -= direct[0]
        h[p, p] -= fb.KAPPA[ch] * direct[1] + fb.CHARGE[ch] * direct[2] + intrinsic[ch] * direct[0]
    xx = block_diag(*([x] * len(channels)), np.eye(len(n) - len(channels) * size))
    n = xx.T @ n @ xx
    h = xx.T @ h @ xx
    surface = np.zeros((len(n), len(channels)))
    for i, ch in enumerate(channels):
        p = slice(i * num, (i + 1) * num)
        n[p, p] += np.eye(num)
        h[p, p] += fb.KAPPA[ch] * kin + fb.CHARGE[ch] * coul + intrinsic[ch] * np.eye(num)
        surface[p, i] = edge
    n = _symmetric(n)
    h = _symmetric(h) - ref * n
    k = num * len(channels)
    # Restore the intrinsic binding omitted from the projected scalar
    # channels, in a Hermitian representation. Compact states orthogonal
    # to these cluster channels receive no shift.
    shift = np.repeat((c.thresholds - intrinsic)[channels], num)
    if matching == "symmetric":
        dual = _power(n[:k, :k], -0.5) @ n[:k, :]
        h += dual.T @ (shift[:, None] * dual)
    elif matching == "channel":
        # Independent channel projectors can overlap in the interaction region.
        for i in range(len(channels)):
            p = slice(i * num, (i + 1) * num)
            dual = _power(n[p, p], -0.5) @ n[p, :]
            h += dual.T @ (shift[i * num] * dual)
    else:
        raise ValueError("unknown threshold prescription")
    vals, v = eigh(n)
    if vals[0] < -1.0e-9 * vals[-1] or not 0 < tol < 1:
        raise ArithmeticError(f"invalid projected metric {vals[0]}")
    keep = vals > tol * vals[-1]
    y = v[:, keep] / np.sqrt(vals[keep])
    return Block(_symmetric(y.T @ h @ y), surface.T @ y, xx @ y, rank, vals[0])


def blocks(model, radius=40.0, num=72, width=7.0, rcond=1.0e-7, tol=1.0e-11, matching="symmetric"):
    return {
        key: _sector(model, key, radius, num, width, rcond, tol, matching) for key in model.diagonal
    }


def assemble(model, sectors, J, *, sd_scale=1.0, dd_scale=1.0):
    """Build the entire real symmetric Hamiltonian before taking its resolvent."""
    keys = SECTORS[J]
    h = block_diag(*(sectors[k].ham for k in keys))
    edge = block_diag(*(sectors[k].edge for k in keys))
    start = np.cumsum([0] + [len(sectors[k].ham) for k in keys])
    for i, ki in enumerate(keys[1:], start=1):
        p = slice(start[i], start[i + 1])
        left = sectors[ki].transform
        for j, kj in enumerate(keys[: i + 1]):
            q = slice(start[j], start[j + 1])
            pair = (ki[1], kj[1])
            if j == 0:
                mat = sd_scale * model.sd[pair]
            elif pair in model.dd:
                # For spin two on both sides, J=0 and J=2 angular
                # coefficients are -2 and 3/7 respectively.
                mat = dd_scale * (-14 / 3 if J == 0 else 1) * model.dd[pair]
            else:
                continue
            v = (left.T @ mat) @ sectors[kj].transform
            h[p, q] += v
            if i != j:
                h[q, p] += v.T
    return _symmetric(h), edge


def four_body_fit(h, v, target):
    """Minimum strength making the lowest eigenvalue equal the ⁴He target.

    Solve V u = λ (H + qV - E) u with q large enough for a positive
    denominator. At q−1/λ_max the shifted Hamiltonian is positive semidefinite.
    No reaction observable enters this condition.
    """
    a = h - target * np.eye(len(h))
    for q in (0.0, 64.0, 256.0, 1024.0, 4096.0):
        try:
            high = len(h) - 1
            val = eigh(v, a + q * v, subset_by_index=(high, high), eigvals_only=True)[0]
        except np.linalg.LinAlgError:
            continue
        if val > 0:
            return float(q - 1 / val)
    raise ArithmeticError("could not bracket the alpha ground state")


def diagonalize(
    model, sectors, *, radius=40.0, sd_scale=1.0, dd_scale=1.0, four_index=None, four_strength=None
):
    if four_index is None and four_strength is not None:
        raise ValueError("four-body strength requires a range")
    ans = []
    t = model.clusters.thresholds
    for J in (0, 2):
        h, edge = assemble(model, sectors, J, sd_scale=sd_scale, dd_scale=dd_scale)
        if four_index is not None:
            terms = []
            for key in SECTORS[J]:
                z = sectors[key].transform
                terms.append(_symmetric(z.T @ model.hyper[key][four_index] @ z))
            v4 = block_diag(*terms)
            if four_strength is None:
                four_strength = four_body_fit(h, v4, -28.30 - t[0])
            h += four_strength * v4
        poles, v = eigh(h, overwrite_a=True, check_finite=True, driver="evd")
        ans.append(Surface(J, radius, t[0] - t[1:], poles, edge @ v))
    return tuple(ans), four_strength


def solve(model, *, sd_scale=1.0, dd_scale=1.0, four_index=None, **opts):
    sectors = blocks(model, **opts)
    return diagonalize(
        model,
        sectors,
        radius=opts.get("radius", 40.0),
        sd_scale=sd_scale,
        dd_scale=dd_scale,
        four_index=four_index,
    )[0]


def save(path, pair):
    a, b = pair
    if (
        a.fixed != b.fixed
        or a.spinor != b.spinor
        or a.J != 0
        or b.J != 2
        or a.radius != b.radius
        or not np.array_equal(a.release, b.release)
    ):
        raise ValueError("incompatible coupled sectors")
    if hasattr(a, "coefficients") or hasattr(b, "coefficients"):
        from .shifted import WINDOW, Response

        if not all(isinstance(x, Response) for x in pair):
            raise ValueError("incompatible response representations")
        np.savez_compressed(
            path,
            radius=a.radius,
            release=a.release,
            window_mev=WINDOW,
            series0=a.coefficients,
            series2=b.coefficients,
        )
        return
    np.savez_compressed(
        path,
        radius=a.radius,
        release=a.release,
        e0=a.poles,
        u0=a.edge,
        e2=b.poles,
        u2=b.edge,
        fixed=a.fixed,
        **({"spinor": True} if a.spinor else {}),
    )


def load(path):
    with np.load(Path(path), allow_pickle=False) as z:
        if "series0" in z:
            from .shifted import WINDOW, Response

            if "window_mev" not in z or not np.array_equal(z["window_mev"], WINDOW):
                raise ValueError("incompatible energy window")
            return tuple(
                Response(j, z["radius"].item(), z["release"], z[f"series{j}"]) for j in (0, 2)
            )
        return tuple(
            Surface(
                j,
                z["radius"].item(),
                z["release"],
                z[f"e{j}"],
                z[f"u{j}"],
                bool(z["fixed"]) if "fixed" in z else False,
                bool(z["spinor"]) if "spinor" in z else False,
            )
            for j in (0, 2)
        )
