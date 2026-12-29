"""Check the microscopic metric and the matching contribution separately."""

import numpy as np
from scipy.linalg import block_diag, eigvalsh, lapack, solve_triangular

from . import expanded, radial_precision, tensor_radial
from . import four_body as fb


def symmetric(a):
    return (a + a.T) / 2


def channels(j):
    if j not in (0, 2):
        raise ValueError("invalid sector")
    return [0, 1, 2] + ([1, 2] if j else [])


def thresholds(energies):
    return np.array([0.0, energies[1] - 2 * energies[0], energies[2] - 2 * energies[0]])


def select(j, base, nc, widths):
    """Take entire closed products at each selected relative width."""
    n, h, w, e, meta = base
    p = len(channels(j)) * len(w)
    q = p + len(meta)
    size = nc * (2 + j)
    block = len(meta) // len(expanded.RADII)
    count = block * widths
    if (
        q + size > len(n)
        or nc < 0
        or not 0 < widths <= len(expanded.RADII)
        or block * len(expanded.RADII) != len(meta)
        or any(row["width_index"] != expanded.RADII[i // block] for i, row in enumerate(meta))
    ):
        raise ValueError("unexpected layout or selection")
    if count == len(meta):
        ix = np.s_[: q + size, : q + size]
    else:
        k = np.r_[: p + count, q : q + size]
        ix = np.ix_(k, k)
    return n[ix], h[ix], w, e, meta[:count]


def condensed_checks(j, base, sizes=(7, 8, 9, 10)):
    """Schur complements after eliminating compact and closed coordinates.

    One factorization per positive form suffices for all requested leading
    sections, independent of the eventual open-channel radial expansion.
    """
    n, h, w, e, meta = base
    p = len(channels(j)) * len(w)
    q = p + len(meta)
    block = len(meta) // len(expanded.RADII)
    if (
        not sizes
        or min(sizes) < 1
        or max(sizes) > len(expanded.RADII)
        or not block
        or block * len(expanded.RADII) != len(meta)
        or any(row["width_index"] != expanded.RADII[i // block] for i, row in enumerate(meta))
    ):
        raise ValueError("invalid closed width scan")
    nc = len(n) - q
    order = np.r_[q : len(n), p : p + max(sizes) * block]
    results = {k: [] for k in sizes}
    for form in (n, h + (35 - 2 * e[0]) * n):
        c, info = lapack.dpotrf(
            form[np.ix_(order, order)].T, lower=1, clean=False, overwrite_a=True
        )
        if info:
            raise ArithmeticError(f"nonpositive interior block at pivot {info}")
        x = solve_triangular(c, form[order, :p], lower=True, check_finite=False)
        for k in sizes:
            b = x[: nc + k * block]
            results[k].append(symmetric(form[:p, :p] - b.T @ b))
    return results


def interface_check(j, widths, energies, forms, split, outer=24):
    """Minimum generalized eigenvalues after elimination of outer polynomials."""
    t = thresholds(energies)
    blocks = [[], []]
    m = len(widths)
    for ch in channels(j):
        n, k = radial_precision.radial_interval(widths, ch, j if ch else 0, split, outer)
        for a, parts in zip((n, k + (35 + t[ch]) * n), blocks, strict=True):
            delta = a[:m, :m] - a[:m, m:] @ np.linalg.solve(a[m:, m:], a[m:, :m])
            parts.append(symmetric(delta))
    return [
        float(eigvalsh(b + block_diag(*pieces), b)[0])
        for b, pieces in zip(forms, blocks, strict=True)
    ]


def free(widths, ch, ell, t):
    norm, k, q = tensor_radial.direct(widths, ch, ell)
    return norm, fb.KAPPA[ch] * k + fb.CHARGE[ch] * q + t * norm


def radial_forms(j, widths, energies, order):
    """Project only the microscopic remainders after free terms are removed."""
    from .radial_projection import project

    t = thresholds(energies)
    parts = []
    for ch in channels(j):
        ell = j if ch else 0
        norm, ham = free(widths, ch, ell, t[ch])
        f, k, edge, x = project(widths, ch, ell, order)
        parts.append((norm, ham, f, k + t[ch] * f, edge, x))
    return [block_diag(*items) for items in zip(*parts, strict=True)]


def projected_check(j, widths, energies, forms, order):
    n, h, f, k, _, x = radial_forms(j, widths, energies, order)
    return [
        float(eigvalsh(symmetric(ref + x.T @ (a - b) @ x), ref)[0])
        for a, b, ref in zip(forms, (n, h + 35 * n), (f, k + 35 * f), strict=True)
    ]


def projected(j, base, order=48, indices=None):
    n, h, w, e, meta = base
    m = len(channels(j)) * len(w)
    ix = np.arange(len(w)) if indices is None else np.asarray(indices)
    ids = (len(w) * np.arange(3 + j)[:, None] + ix).ravel()
    n0, h0, f, k, s, x = radial_forms(j, w[ix], e, order)
    head = len(f)

    def modify(a, b, r):
        y = np.empty((head + len(a) - m,) * 2)
        y[:head, :head] = symmetric(r + x.T @ (a[np.ix_(ids, ids)] - b) @ x)
        y[:head, head:] = x.T @ a[ids, m:]
        y[head:, :head] = y[:head, head:].T
        y[head:, head:] = a[m:, m:]
        return y

    nn = modify(n, n0, f)
    hh = modify(h - 2 * e[0] * n, h0, k)
    return hh, nn, np.pad(s, ((0, 0), (0, len(n) - m))), -thresholds(e)[1:]


def dual_forms(j, widths, energies, order, shift, indices=None):
    from .radial_projection import energy_project

    t = thresholds(energies)
    ix = np.arange(len(widths)) if indices is None else np.asarray(indices)
    w = widths[ix]
    n, h, f, k, s, x = radial_forms(j, w, energies, order)
    y = block_diag(
        *[energy_project(w, ch, j if ch else 0, order, shift + t[ch]) for ch in channels(j)]
    )
    ids = (len(widths) * np.arange(3 + j)[:, None] + ix).ravel()
    return n, h, f, k, s, x, y, ids


def dual(j, base, order=48, shift=35.0, indices=None):
    n, h, w, e, meta = base
    m = len(channels(j)) * len(w)
    n0, h0, f, k, s, x, y, ids = dual_forms(j, w, e, order, shift, indices)
    head = len(f)
    hn = h - 2 * e[0] * n

    def apply(a, b, r, p):
        u = np.empty((head + len(a) - m,) * 2)
        u[:head, :head] = symmetric(r + p.T @ (a[np.ix_(ids, ids)] - b) @ p)
        u[:head, head:] = p.T @ a[ids, m:]
        u[head:, :head] = u[:head, head:].T
        u[head:, head:] = a[m:, m:]
        return u

    nn = apply(n, n0, f, x)
    hh = apply(hn + shift * n, h0 + shift * n0, k + shift * f, y)
    hh[:head] -= shift * nn[:head]
    hh[head:, :head] = hh[:head, head:].T
    hh[head:, head:] = hn[m:, m:]
    return hh, nn, np.pad(s, ((0, 0), (0, len(n) - m))), -thresholds(e)[1:]
