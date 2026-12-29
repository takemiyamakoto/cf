"""Diagnose failure of the full mass projection in the entrance block alone."""

from math import comb

import mpmath
import numpy as np

from . import four_body as fb
from . import paired_basis, restricted_match


def _radial(mp, split):
    """Independent S-wave interior and full integrals via lower incomplete gamma."""
    w = [mp.mpf(float(v)) for v in paired_basis.widths()]
    c = [mp.sqrt(4 * v ** mp.mpf("1.5") / mp.sqrt(mp.pi)) for v in w]
    n = len(w)
    mass, kinetic, point = (mp.matrix(n) for _ in range(3))
    for i, u in enumerate(w):
        for j, v in enumerate(w[: i + 1]):
            z = (u + v) / 2
            end = z * split**2 if split is not None else mp.inf

            def integral(k):
                a = mp.mpf(k + 1) / 2
                return c[i] * c[j] * mp.gammainc(a, 0, end) / (2 * z**a)

            mass[i, j] = mass[j, i] = integral(2)
            point[i, j] = point[j, i] = integral(1)
            kinetic[i, j] = kinetic[j, i] = integral(0) - (u + v) * mass[i, j] + u * v * integral(4)
    return mass, kinetic, point


def _words(mp, pair, size):
    a, b = pair
    return mp.matrix(a[:size, :size].tolist()) + mp.matrix(b[:size, :size].tolist())


def inspect(u, split=32, count=16, digits=80):
    """Find a direction negative in H+35N and check it on the actual pencil."""
    n = len(paired_basis.widths())
    if not 1 <= count <= n or not np.isfinite(split) or split <= 0 or digits < 40:
        raise ValueError("invalid entrance basis or working precision")
    mp = mpmath.mp.clone()
    mp.dps = digits
    whole = _radial(mp, None)
    inside = _radial(mp, mp.mpf(float(split)))
    projection = mp.inverse(whole[0]) * inside[0][:, :count]

    full = _words(mp, u.forms[1], n)
    full = (full + full.T) / 2
    mp.cholesky(full)
    projected = projection.T * full * projection
    terms = [
        mp.mpf(float(scale)) * (a[:count, :count] - projection.T * b * projection)
        for a, b, scale in zip(inside, whole, (35, fb.KAPPA[0], fb.CHARGE[0]), strict=True)
    ]
    energy = projected + terms[0] + terms[1] + terms[2]
    # Fix the direct interior L² norm to one so the numbers are in MeV.
    inv = mp.inverse(mp.cholesky(inside[0][:count, :count]))
    transformed = inv * energy * inv.T
    values, vectors = mp.eigsy((transformed + transformed.T) / 2)
    v = inv.T * vectors[:, 0]
    if values[0] >= 0:
        raise ArithmeticError("no negative entrance direction")
    if v[max(range(count), key=lambda i: abs(v[i]))] < 0:
        v = -v

    def along(a):
        return (v.T * a * v)[0]

    actual = restricted_match.apply(u, split, n)[0]
    check = along(_words(mp, (actual[1, :, :, 0], actual[1, :, :, 1]), count))
    norm = along(_words(mp, (actual[0, :, :, 0], actual[0, :, :, 1]), count))
    if check >= 0 or norm <= 0 or abs(check - values[0]) > mp.mpf("1e-14"):
        raise ArithmeticError("failed to confirm energy sign on two-word reduction")
    return dict(
        J=u.j,
        split_fm=split,
        entrance=count,
        tail_rank=n,
        digits=digits,
        projected_positive_mev=float(along(projected)),
        mass_defect_mev=float(along(terms[0])),
        kinetic_defect_mev=float(along(terms[1])),
        coulomb_defect_mev=float(along(terms[2])),
        total_mev=float(values[0]),
        pencil_mev=float(check),
        discrepancy_mev=float(abs(check - values[0])),
        restricted_norm=float(norm),
        **{f"x{i}": mp.nstr(x, 40) for i, x in enumerate(v)},
    )


def diagnostics(reductions):
    return [inspect(reductions[j, 9, 9]) for j in (0, 2)]


def _tapered(mp, split, width):
    """Mass under a quintic switch on [split-width, split], integrated analytically."""
    if not 0 < width < split:
        raise ValueError("need a positive switch width below the join radius")
    s, w = mp.mpf(split), mp.mpf(width)
    left = s - w
    # 1 - 10 x³ + 15 x⁴ - 6 x⁵ on 0 < x = (r-left)/width < 1.
    coeff = [mp.zero] * 6
    for p, f in ((3, 10), (4, -15), (5, 6)):
        for i in range(p + 1):
            coeff[i] += f * comb(p, i) * (-left) ** (p - i) / w**p
    nodes = [mp.mpf(float(x)) for x in paired_basis.widths()]
    out = mp.matrix(len(nodes))
    for i, u in enumerate(nodes):
        for j, v in enumerate(nodes[: i + 1]):
            z = (u + v) / 2

            def moments(r):
                e = mp.exp(-z * r * r)
                g = [mp.sqrt(mp.pi / z) * mp.erfc(mp.sqrt(z) * r) / 2, e / (2 * z)]
                for k in range(2, 8):
                    g.append(((k - 1) * g[-2] + r ** (k - 1) * e) / (2 * z))
                return g[2:]

            a, b = moments(left), moments(s)
            full = mp.sqrt(mp.pi / z) / (4 * z)
            sub = mp.fsum(t * (x - y) for t, x, y in zip(coeff, a, b, strict=True))
            out[i, j] = out[j, i] = (
                4 * (u * v) ** mp.mpf("0.75") / mp.sqrt(mp.pi) * (full - b[0] - sub)
            )
    return out


def taper_scan(reductions):
    """Test positive energy on the 16-dimensional entrance block at 32 fm."""
    mp = mpmath.mp.clone()
    mp.dps = 80
    split, count = 32, 16
    whole = _radial(mp, None)
    inside = _radial(mp, mp.mpf(split))
    n = len(paired_basis.widths())
    dual = mp.inverse(whole[0])
    inv = mp.inverse(mp.cholesky(inside[0][:count, :count]))

    def free(forms):
        m, k, c = forms
        return 35 * m + float(fb.KAPPA[0]) * k + float(fb.CHARGE[0]) * c

    b = free(inside)[:count, :count]
    rows = []
    for width in range(0, 25, 2):
        g = _tapered(mp, split, width) if width else inside[0]
        t = dual * g[:, :count]
        for j in (0, 2):
            u = reductions[j, 9, 9]
            delta = _words(mp, u.forms[1], n) - free(whole)
            a = inv * (b + t.T * delta * t) * inv.T
            x = mp.eigsy((a + a.T) / 2, eigvals_only=True)[0]
            rows.append(
                dict(
                    J=j,
                    split_fm=split,
                    entrance=count,
                    tail_rank=n,
                    width_fm=width,
                    min_shifted_mev=float(x),
                )
            )
    return rows
