"""Two-leg restriction of the nonlocal part of a finite channel pencil."""

from functools import lru_cache

import mpmath
import numpy as np
from scipy.linalg import block_diag

from . import cluster_ladder as cl
from . import four_body as fb
from . import integral_match, paired_basis, paired_match, radial_precision, shifted


def _pair(a):
    return paired_match._pair(np.array(a.tolist(), dtype=object))


@lru_cache(maxsize=8)
def _geometry(ell):
    if ell not in (0, 2):
        raise ValueError("expected S or D wave")
    mp = mpmath.mp.clone()
    mp.dps = 80
    w = tuple(mp.mpf(float(v)) for v in paired_basis.widths())
    p = ell + mp.mpf("1.5")
    c = tuple(mp.sqrt(2 * v**p / mp.gamma(p)) for v in w)
    n = len(w)
    mass, kinetic, point = (mp.matrix(n, n) for _ in range(3))
    for i, u in enumerate(w):
        for j, v in enumerate(w[: i + 1]):
            z = (u + v) / 2
            m = (mp.sqrt(u * v) / z) ** p
            mass[i, j] = mass[j, i] = m
            kinetic[i, j] = kinetic[j, i] = p * u * v * m / z
            point[i, j] = point[j, i] = c[i] * c[j] * mp.gamma(ell + 1) / (2 * z ** (ell + 1))
    return mp, w, c, mass, kinetic, point


@lru_cache(maxsize=40)
def _dual(ell, rank):
    """Project onto radial differences cancelling powers 0 through n-rank-1."""
    mp, w, c, mass, *_ = _geometry(ell)
    n = len(w)
    # On each sliding window use barycentric weights, the null vector of
    # the (window size - 1) by (window size) Vandermonde matrix.
    size = n - rank + 1
    columns = mp.matrix(n, rank)
    for start in range(rank):
        nodes = w[start : start + size]
        for i, v in enumerate(nodes, start):
            columns[i, start] = 1 / (c[i] * mp.fprod(v - u for u in nodes if u != v))
        scale = max(abs(x) for x in columns[:, start])
        for i in range(start, start + size):
            columns[i, start] /= scale
    gram = columns.T * mass * columns
    mp.cholesky(gram)
    return columns * (gram**-1) * columns.T


@lru_cache(maxsize=96)
def _tail(ell, split):
    mp, w, c, *_ = _geometry(ell)
    tail = mp.matrix(len(w), len(w))
    for i, u in enumerate(w):
        for j, v in enumerate(w[: i + 1]):
            q = radial_precision._tails(mp, (u + v) / 2, mp.mpf(float(split)))
            tail[i, j] = tail[j, i] = c[i] * c[j] * q[2 * ell + 2]
    return tail


def _validate_rank(rank):
    if (
        isinstance(rank, bool)
        or not isinstance(rank, (int, np.integer))
        or not 0 <= rank <= len(paired_basis.widths())
    ):
        raise ValueError("invalid tail rank")


@lru_cache(maxsize=512, typed=True)
def transform(ell, split, rank):
    """Return the two-word map g -> g - projection(1[r>split] g)."""
    mp, w, *_ = _geometry(ell)
    _validate_rank(rank)
    if not np.isfinite(split) or split <= 0:
        raise ValueError("invalid radius or tail rank")
    a = mp.eye(len(w))
    if rank:
        a -= _dual(ell, int(rank)) * _tail(ell, split)
    return _pair(a)


@lru_cache(maxsize=5)
def _direct(ch, ell):
    mp, _, _, mass, kinetic, point = _geometry(ell)
    return _pair(mass), _pair(
        kinetic * mp.mpf(float(fb.KAPPA[ch])) + point * mp.mpf(float(fb.CHARGE[ch]))
    )


def _blocks(pairs):
    return tuple(block_diag(*row) for row in zip(*pairs, strict=True))


def _difference(a, b):
    return cl._sum(a, (-b[0], -b[1]))


def residuals(u, center=shifted.ENERGY):
    """Remove the uncut free direct pencil, retaining all microscopic corrections."""
    channels = integral_match.channels(u.j)
    masses = []
    hams = []
    for ch in channels:
        mass, ham = _direct(ch, u.j if ch else 0)
        if ch:
            t = _difference(
                (u.energies[ch], u.energy_low[ch]), (2 * u.energies[0], 2 * u.energy_low[0])
            )
            ham = cl._sum(ham, cl._product(mass, t))
        masses.append(mass)
        hams.append(ham)
    n, h = _blocks(masses), _blocks(hams)
    free = [
        n,
        cl._sum(h, cl._product(n, (35.0, 0.0))),
        _difference(h, cl._product(n, (center, 0.0))),
        cl._product(n, (-shifted.STEP, 0.0)),
    ]
    entries = (*u.forms, *u.coefficients)
    if len(entries) < 4 or any(m.shape != n[0].shape for a in entries for m in a):
        raise ValueError("wrong microscopic ordering")
    return [_difference(a, b) for a, b in zip(entries[:4], free, strict=True)] + list(entries[4:])


def apply(u, split, rank, *, product_start=None, center=shifted.ENERGY, delta=None):
    """Restrict both nonlocal legs while evaluating the direct interior exactly."""
    _validate_rank(rank)
    if delta is not None and len(delta) != len(u.forms) + len(u.coefficients):
        raise ValueError("incomplete residual pencil")
    if product_start is None:
        product_start = split
    a, g, release = paired_match.cut(u, split, product_start=product_start, center=center)
    if rank == 0:
        return a, g, release
    if delta is None:
        delta = residuals(u, center)
    T = _blocks([transform(0, split, rank)] + [transform(u.j, product_start, rank)] * (2 + u.j))
    TT = tuple(v.T for v in T)
    for i, b in enumerate(delta):
        restricted = cl._matmul(TT, cl._matmul(b, T, 1), 1)
        change = _difference(restricted, b)
        result = cl._sum((a[i, :, :, 0], a[i, :, :, 1]), change)
        sym = cl._sum(result, tuple(x.T for x in result))
        a[i] = np.stack(sym, -1) * 0.5
    return a, g, release
