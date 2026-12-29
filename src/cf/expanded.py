"""Four-body channel products, closed pseudostates and finite-radius matching."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import csr_matrix, hstack
from scipy.special import roots_legendre

from . import continuum, spinor_study, spinors
from . import four_body as fb
from . import tensor_radial as rad

RADIUS = 40.0
RADII = (0, 2, 4, 6, 8, 9, 3, 7, 1, 5)


@dataclass
class Pencil:
    """Order the surface polynomials first, closed products next, compact states last."""

    h: np.ndarray
    n: np.ndarray
    s: np.ndarray
    release: np.ndarray
    j: int
    num: int
    rank: int
    tiers: np.ndarray
    radial: np.ndarray

    def select(self, compact, tier, count):
        m = self.num * (3 + self.j)
        base = m + len(self.tiers)
        stop = base + compact * (2 + self.j)
        if (
            stop > len(self.h)
            or compact < 0
            or not 0 <= tier <= max(self.tiers, default=0)
            or count < 0
            or count > 1 + max(self.radial, default=-1)
        ):
            raise ValueError("basis selection outside assembled space")
        closed = (self.tiers <= tier) & (self.radial < count)
        if closed.all():
            return self.h[:stop, :stop], self.n[:stop, :stop], self.s[:, :stop]
        ix = np.r_[np.arange(m), m + np.flatnonzero(closed), np.arange(base, stop)]
        ij = np.ix_(ix, ix)
        return self.h[ij], self.n[ij], self.s[:, ix]


def contract(j, clusters, spectra, widths, lower, scale, *, counts=(9, 35), radii=RADII):
    """Contract lower triangular primitive matrices without materializing a dense projector."""
    rows = list(spinors.channel_rows(j, clusters, widths))
    p = len(rows)
    if lower.shape != (len(scale), len(scale), 3) or p > len(scale):
        raise ValueError("inconsistent primitive matrix")
    ground = csr_matrix(
        ([r[4] for r in rows], (np.arange(p), [r[3] for r in rows])),
        shape=(p, (3 + j) * len(widths)),
    )
    extra, metadata = continuum.contraction(j, spectra, widths, counts, indices=radii)
    x = hstack((ground, extra), format="csr").multiply(scale[:p, None]).tocsr()
    m = x.shape[1]
    q = len(lower) - p
    out = []
    for entry in (0, 1):
        a = lower[:, :, entry]
        y = np.empty((m + q, m + q))
        # Symmetric matrix products for cluster pairs. Compact primitives have
        # one nonzero coefficient each, so their contraction is diagonal scaling.
        z = a[:p, :p] + a[:p, :p].T
        z[np.diag_indices(p)] *= 0.5
        b = (x.T @ z) @ x
        y[:m, :m] = (b + b.T) * 0.5
        y[:m, m:] = (x.T @ np.ascontiguousarray(a[p:, :p].T)) * scale[None, p:]
        y[m:, :m] = y[:m, m:].T
        u = y[m:, m:]
        np.add(a[p:, p:], a[p:, p:].T, out=u)
        u[np.diag_indices(q)] *= 0.5
        u *= scale[p:, None] * scale[None, p:]
        out.append(y)
    return *out, metadata


def radial_interval(widths, ch, ell, split, num):
    # Keep the microscopic Gaussians on the inner interval. Only the direct
    # (asymptotic) terms outside that interval are replaced.
    widths = rad._check(widths, ch, ell)
    if not 0 < split < RADIUS or num < 3:
        raise ValueError("invalid matching interval")
    a = widths[:, None]
    c = (
        np.sqrt(4 * np.pi) * (a / np.pi) ** 0.75
        if ell == 0
        else np.sqrt(16 * a**3.5 / (15 * np.sqrt(np.pi)))
    )

    def g(r):
        return c * r ** (ell + 1) * np.exp(-a * r * r / 2)

    ng = len(widths)
    q, w = roots_legendre(max(160, 2 * num))
    r = (q + 1) * (split / 2)
    b = g(r).T
    db = b * ((ell + 1) / r[:, None] - r[:, None] * a.T)
    kappa, charge = fb.KAPPA[ch], fb.CHARGE[ch]

    def weak(b, db, r, w):
        n = (b.T * w) @ b
        v = charge / r + kappa * ell * (ell + 1) / r**2
        k = (b.T * (w * v)) @ b + kappa * (db.T * w) @ db
        return (n + n.T) * 0.5, (k + k.T) * 0.5

    ni, ki = weak(b, db, r, w * (split / 2))
    nf, kf, qf = rad.direct(widths, ch, ell)
    # Outer element has prescribed left value and free outer boundary.
    d = RADIUS - split
    r = split + (q + 1) * (d / 2)
    polys = np.polynomial.legendre.legvander(q, num)
    b = np.hstack([(1 - q[:, None]) * 0.5 * g(split).T, polys[:, 1:] + polys[:, :-1]])
    db = np.hstack(
        [
            -np.ones((len(r), 1)) * g(split).T / d,
            np.cumsum(polys[:, :-1] * (2 * np.arange(num) + 1), axis=1) * 2 / d,
        ]
    )
    n, k = weak(b, db, r, w * (d / 2))
    n[:ng, :ng] += ni - nf
    k[:ng, :ng] += ki - kappa * kf - charge * qf
    return (n + n.T) * 0.5, (k + k.T) * 0.5


def direct_match(
    j,
    norm,
    ham,
    widths,
    energies,
    metadata,
    *,
    split=24.0,
    outer=24,
    radii=RADII,
    interval=radial_interval,
):
    if not 0 < split < RADIUS or outer < 3:
        raise ValueError("invalid matching interval")
    channels = [0, 1, 2] if j == 0 else [0, 1, 2, 1, 2]
    ng = len(widths)
    num = ng + outer
    m = ng * len(channels)
    t = np.array([2 * energies[0], energies[1], energies[2]])
    if (
        j not in (0, 2)
        or ham.shape != norm.shape
        or norm.shape != (len(norm), len(norm))
        or len(norm) < m + len(metadata)
        or (len(norm) - m - len(metadata)) % (j + 2)
        or not np.isfinite(t).all()
        or np.any(t[0] <= t[1:])
    ):
        raise ValueError("inconsistent channel matrices or thresholds")
    count = outer * len(channels)
    n = np.zeros((count + len(norm),) * 2)
    h = np.zeros_like(n)
    n[count:, count:] = norm
    h[count:, count:] = ham
    s = np.zeros((len(channels), len(n)))
    for i, ch in enumerate(channels):
        nn, kk = interval(widths, ch, j if ch else 0, split, outer)
        ix = np.r_[count + i * ng : count + (i + 1) * ng, i * outer : (i + 1) * outer]
        ii = np.ix_(ix, ix)
        n[ii] += nn
        h[ii] += kk + t[ch] * nn
        s[i, i * outer : (i + 1) * outer] = 2
    h -= t[0] * n
    return Pencil(
        h,
        n,
        s,
        t[0] - t[1:],
        j,
        num,
        ng,
        np.array([r["tier"] for r in metadata], int),
        np.array([radii.index(r["width_index"]) for r in metadata], int),
    )


def build(j, fit, clusters, spectra, compact, jobs, *, counts=None, radii=RADII):
    """The complete finite products at 15 open widths and the specified closed widths."""
    w = spinor_study.radial_widths()
    rows = [
        *spinors.channel_rows(j, clusters, w),
        *spinors.compact_rows(j, compact, (3 + j) * len(w)),
    ]
    scale, lower = spinors.elements(rows, j, fit, jobs, compensated=True)
    if counts is None:
        counts = tuple(len(c.energies) - 1 for c in spectra[:2])
    n, h, meta = contract(j, clusters, spectra, w, lower, scale, counts=counts, radii=radii)
    return n, h, w, np.array([x.energy for x in clusters]), meta


def extensions(j, fit, clusters, spectra, compact, jobs):
    """Only evaluate new pairs when five extra ground-channel widths are inserted."""
    widths = spinor_study.radial_widths()
    added = 1 / np.geomspace(0.60, 12.0, 29)[[17, 13, 19, 9, 15]] ** 2
    old = list(spinors.channel_rows(j, clusters, widths))
    rows = old + list(spinors.compact_rows(j, compact, (3 + j) * len(widths)))
    nr = len(rows)
    new = list(spinors.channel_rows(j, clusters, added))
    scale, lower = spinors.elements(rows + new, j, fit, jobs, start=nr, compensated=True)

    def ground(b, sc):
        return csr_matrix(
            (np.array([r[4] for r in b]) * sc, (np.arange(len(b)), [r[3] for r in b]))
        )

    extra, _ = continuum.contraction(j, spectra, widths, (9, 35), indices=RADII)
    p = len(old)
    x = hstack((ground(old, scale[:p]), extra.multiply(scale[:p, None]))).tocsr()
    y = ground(new, scale[nr:])
    data = dict(w=added)
    for i, key in enumerate("nh"):
        mat = lower[nr:, :, i]
        b = y.T @ mat[:, :nr]
        cross = np.hstack([b[:, :p] @ x, b[:, p:] * scale[None, p:nr]])
        z = mat[:, nr:] + mat[:, nr:].T
        z[np.diag_indices(len(z))] *= 0.5
        u = (y.T @ z) @ y
        data[key] = np.hstack([cross, (u + u.T) * 0.5])
    return data


def insert(j, base, ext, compact):
    """Return nested open radial scans, keeping the chosen compact prefix."""
    a, b, w, e, meta = base
    m = (3 + j) * len(w)
    size = m + len(meta) + (j + 2) * compact
    if size > len(a) or len(a) != len(b):
        raise ValueError("inconsistent compact prefix")

    def augment(y, key):
        add = ext[key]
        f = add[:, :size]
        g = add[:, len(y) :]
        return np.block([[y[:size, :size], f.T], [f, g]])

    na, ha = augment(a, "n"), augment(b, "h")
    for nw in range(len(ext["w"]) + 1):
        channel = np.c_[
            np.arange(m).reshape(3 + j, -1),
            size + np.arange(len(ext["w"]) * (3 + j)).reshape(3 + j, -1)[:, :nw],
        ]
        select = np.r_[channel.ravel(), np.arange(m, size)]
        ix = np.ix_(select, select)
        yield na[ix], ha[ix], np.r_[w, ext["w"][:nw]], e, meta
