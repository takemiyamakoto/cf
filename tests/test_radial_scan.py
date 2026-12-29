"""Compare reduced radial equations with independent full-matrix solutions."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.linalg import block_diag, eigvalsh

from cf import expanded, radial_precision, radial_projection, radial_scan, shifted
from cf import four_body as fb
from cf import integral_match as im
from cf import tensor_radial as radial


def _model(j):
    # Separated Gaussian channels with weak symmetric coupling. The compact
    # block has a bound state, so the collision pencil itself is indefinite.
    w = np.array([0.17, 0.027, 0.007, 0.0025])
    e = np.array([-2.2, -8.2, -7.6])
    norm, ham = [], []
    for ch in [0, 1, 2] if j == 0 else [0, 1, 2, 1, 2]:
        n, k, q = radial.direct(w, ch, j if ch else 0)
        threshold = e[ch] if ch else 2 * e[0]
        norm.append(n)
        ham.append(fb.KAPPA[ch] * k + fb.CHARGE[ch] * q + threshold * n)
    meta = [dict(tier=i, width_index=k) for k in expanded.RADII[:2] for i in (1, 2)]
    nc = len(meta) + 2 * (j + 2)
    norm.append(np.eye(nc))
    ham.append(np.diag(2 * e[0] + np.r_[np.linspace(0.7, 3.0, nc - 1), -5.0]))
    rng = np.random.default_rng(837 + j)

    def coupled(blocks, amount):
        a = block_diag(*blocks)
        u = rng.normal(size=a.shape)
        return a + amount * (u + u.T)

    return coupled(norm, 1e-5), coupled(ham, 3e-4), w, e, meta


def _schur(a, m):
    return a[:m, :m] - a[:m, m:] @ np.linalg.solve(a[m:, m:], a[m:, :m])


def _close(a, b, tol=1e-10):
    # A default absolute tolerance would hide errors in the highest moments.
    scale = np.linalg.norm(b)
    assert scale > 0 and np.linalg.norm(a - b) <= tol * scale


@pytest.mark.parametrize("j", [0, 2])
def test_interior_energy_recurrence_and_width_subset(j):
    n, h, w, e, meta = base = _model(j)
    interior = radial_scan.eliminate(j, base)
    m = len(w) * (3 + j)
    for a, form in zip((n, h + (35 - 2 * e[0]) * n), interior.forms, strict=True):
        _close(form, _schur(a, m))
    # Independently expand the entire rectangular solution X=A_cc^-1 A_co.
    a, b = h - (2 * e[0] + shifted.ENERGY) * n, -shifted.STEP * n
    x = np.linalg.solve(a[m:, m:], a[m:, :m])
    _close(interior.coefficients[0], a[:m, :m] - a[:m, m:] @ x)
    for i, c in enumerate(interior.coefficients[1:], 1):
        rhs = (b[m:, :m] if i == 1 else 0) - b[m:, m:] @ x
        nxt = np.linalg.solve(a[m:, m:], rhs)
        check = (b[:m, :m] if i == 1 else 0) - b[:m, m:] @ x - a[:m, m:] @ nxt
        _close(c, check)
        x = nxt
    # Elimination must commute with deleting the last Gaussian in every channel.
    keep = np.delete(np.arange(len(h)), np.arange(len(w) - 1, m, len(w)))
    ix = np.ix_(keep, keep)
    small = radial_scan.eliminate(j, (n[ix], h[ix], w[:-1], e, meta))
    subset = interior.subset(len(w) - 1)
    np.testing.assert_array_equal(small.widths, subset.widths)
    for seq, expected in ((subset.forms, small.forms), (subset.coefficients, small.coefficients)):
        for left, right in zip(seq, expected, strict=True):
            _close(left, right)
    for count in (0, len(w) + 1):
        with pytest.raises(ValueError):
            interior.subset(count)


@pytest.mark.parametrize("j,split", [(0, 20.0), (2, 24.0)])
def test_matched_response_against_full_pencil(j, split):
    base = _model(j)
    item = radial_scan.eliminate(j, base)
    response, diagnostics = item.solve(split)
    pencil = expanded.direct_match(j, *base, split=split, interval=radial_precision.radial_interval)
    h, n, s = pencil.h, pencil.n, pencil.s
    assert diagnostics["dimension"] == len(h)
    np.testing.assert_allclose(response.release, pencil.release)
    # Eliminate the outer and internal coordinates simultaneously, leaving
    # only the original open Gaussian coordinates for the positive-form test.
    start = len(h) - len(base[0])
    m = len(base[2]) * (3 + j)
    ids = np.r_[start : start + m, :start, start + m : len(h)]
    for form, ref, key in zip(
        (n, h + 35 * n), item.forms, ("norm_margin", "energy_margin"), strict=True
    ):
        effective = _schur(form[np.ix_(ids, ids)], m)
        margin = eigvalsh(effective, ref)[0]
        assert margin > 0
        assert diagnostics[key] == pytest.approx(margin, rel=1e-9, abs=1e-12)
    a = h - shifted.ENERGY * n
    rhs = s.T
    assert len(response.coefficients) == 8
    for term in response.coefficients:
        x = np.linalg.solve(a, rhs)
        _close(term, s @ x, tol=1e-8)
        rhs = shifted.STEP * (n @ x)
    for energy in (0.0, shifted.ENERGY, shifted.LIMIT):
        direct = np.linalg.inv(s @ np.linalg.solve(h - energy * n, s.T))
        _close(response.derivative(energy), direct, tol=1e-9)
        # A uniform error in the large elastic entries could hide an error
        # in a small outgoing amplitude. Check each partial flux separately.
        waves = (fb.outgoing if j == 0 else radial.outgoing)(
            expanded.RADIUS, pencil.release + energy
        )
        outgoing = np.tile(waves, 1 + j // 2)
        kappa = np.tile(fb.KAPPA[1:], 1 + j // 2)
        lhs = direct[1:, 1:] - np.diag(kappa * outgoing)
        amplitudes = np.linalg.solve(lhs, -direct[1:, 0])
        flux = abs(amplitudes) ** 2 * outgoing.imag * kappa / fb.KAPPA[0]
        assert np.all(flux > 0)
        np.testing.assert_allclose(response.react(energy)[1], flux, atol=0, rtol=1e-8)


@pytest.mark.parametrize("j", [0, 2])
def test_all_closed_prefixes_and_nonpositive_interior(j):
    rng = np.random.default_rng(164 + j)
    w = np.geomspace(0.1, 1.0, len(expanded.RADII))
    e = np.array([-2.2, -8.4, -7.7])
    meta = [dict(width_index=k) for k in expanded.RADII for _ in range(2)]
    m = len(w) * (3 + j)
    size = m + len(meta) + 3 * (2 + j)
    a, b = rng.normal(size=(2, size, size))
    n, h = np.eye(size) + a @ a.T / size, b + b.T
    base = n, h, w, e, meta
    checks = im.condensed_checks(j, base, sizes=(1, 4, len(expanded.RADII)))
    for count, pair in checks.items():
        sub_n, sub_h, *_ = im.select(j, base, 3, count)
        ix = np.r_[: m + 2 * count, m + len(meta) : size]
        np.testing.assert_array_equal(sub_n, n[np.ix_(ix, ix)])
        for actual, form in zip(pair, (sub_n, sub_h + (35 - 2 * e[0]) * sub_n), strict=True):
            _close(actual, _schur(form, m))
    for k in (0, 1):
        bad = n.copy(), h.copy(), w, e, meta
        bad[k][-1, -1] = -1e4
        with pytest.raises(ArithmeticError, match="nonpositive"):
            im.condensed_checks(j, bad)
        with pytest.raises(np.linalg.LinAlgError):
            radial_scan.eliminate(j, bad)


@pytest.mark.parametrize("index", [0, 1])
def test_indefinite_matching_correction_fails_closed(index):
    item = radial_scan.eliminate(0, _model(0))
    forms = list(item.forms)
    forms[index] = np.eye(len(forms[index])) * 1e-8
    modified = replace(item, forms=tuple(forms))
    margins = modified.check(20.0)
    assert margins[index] < 0 < margins[1 - index]
    with pytest.raises(ArithmeticError, match="indefinite"):
        modified.solve(20.0)


@pytest.mark.parametrize("j", [0, 2])
def test_projected_and_dual_positive_forms(j):
    n, h, w, e, _ = base = _model(j)
    order, shift = 8, 35.0
    m = len(w) * (3 + j)
    condensed = radial_scan.eliminate(j, base)
    projected = im.projected(j, base, order)
    hp, np_, sp, release = projected
    _, _, f, k, edge, _ = im.radial_forms(j, w, e, order)
    expected = [
        eigvalsh(_schur(a, len(f)), ref)[0]
        for a, ref in ((np_, f), (hp + shift * np_, k + shift * f))
    ]
    np.testing.assert_allclose(
        im.projected_check(j, w, e, condensed.forms, order), expected, atol=1e-10
    )
    np.testing.assert_array_equal(sp[:, : len(f)], edge)
    # Test nonconsecutive widths and independent congruences for the mass and
    # positive shifted-energy forms. Their projectors have different metrics.
    keep = np.array([0, 2, 3])
    hd, nd, sd, q = im.dual(j, base, order, shift, indices=keep)
    np.testing.assert_array_equal(q, release)
    np.testing.assert_array_equal(sd, sp)
    ix = np.r_[(len(w) * np.arange(j + 3)[:, None] + keep).ravel(), m : len(h)]
    mass, ham, f, k, _, x = im.radial_forms(j, w[keep], e, order)
    y = block_diag(
        *[
            radial_projection.energy_project(
                w[keep], ch, j if ch else 0, order, shift + im.thresholds(e)[ch]
            )
            for ch in im.channels(j)
        ]
    )
    assert np.linalg.norm(x - y) > 1e-5
    for result, matrix, direct, free, transform in (
        (nd, n, mass, f, x),
        (hd + shift * nd, h + (shift - 2 * e[0]) * n, ham + shift * mass, k + shift * f, y),
    ):
        remainder = matrix[np.ix_(ix, ix)].copy()
        remainder[: len(mass), : len(mass)] -= direct
        p = block_diag(transform, np.eye(len(n) - m))
        expected = p.T @ remainder @ p
        expected[: len(f), : len(f)] += free
        _close(result, expected)
