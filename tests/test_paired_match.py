"""Independent open-channel checks for the paired radial solver."""

import os
import shutil

import mpmath
import numpy as np
import pytest
from scipy.special import iv, spherical_jn

from cf import four_body as fb
from cf import paired_basis, paired_match, paired_reduction, shifted

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="paired open-channel solves require C++17",
)


def _split(mp, x):
    y = np.asarray(x.tolist(), dtype=float)
    return y, np.asarray((x - mp.matrix(y.tolist())).tolist(), dtype=float)


def _free(j):
    """Full-space weak forms from closed analytic infinite Gaussian integrals."""
    mp = mpmath.mp.clone()
    mp.dps = 65
    w = [mp.mpf(float(v)) for v in paired_basis.widths()]
    m, n = len(w), len(w) * (j + 3)
    mass, h = mp.zeros(n), mp.zeros(n)
    e = np.array([-2.224525974714865, -8.515359557459037, -7.787019043894134])
    lo = np.array([2.0**-54, -(2.0**-52), 2.0**-53])
    energies = [mp.mpf(a) + mp.mpf(b) for a, b in zip(e.tolist(), lo.tolist(), strict=True)]
    for k, ch in enumerate([0, 1, 2] if j == 0 else [0, 1, 2, 1, 2]):
        ell = j if ch else 0
        p = mp.mpf("1.5") + ell
        threshold = energies[ch] - 2 * energies[0] if ch else 0
        kinetic = mp.mpf(float(fb.KAPPA[ch])) * (2 * ell + 3)
        coulomb = mp.mpf(float(fb.CHARGE[ch])) * mp.gamma(ell + 1) / mp.gamma(p)
        for i, a in enumerate(w, k * m):
            for lidx, b in enumerate(w, k * m):
                den = a + b
                y = (2 * mp.sqrt(a * b) / den) ** p
                mass[i, lidx] = y
                h[i, lidx] = y * (kinetic * a * b / den + coulomb * mp.sqrt(den / 2) + threshold)
    forms = (_split(mp, mass), _split(mp, h + 35 * mass))
    zero = np.zeros((n, n))
    coeff = [
        _split(mp, h - mp.mpf(shifted.ENERGY) * mass),
        _split(mp, -mp.mpf(shifted.STEP) * mass),
        *[(zero, zero)] * 6,
    ]
    return paired_reduction.Reduced(j, e, lo, n, forms, coeff, [])


def _regular(ch, ell, relative_mev, s):
    """Regular weak Neumann response u(s)/(κu'(s))."""
    kappa = float(fb.KAPPA[ch])
    if not ch and not relative_mev:
        b = fb.CHARGE[ch] / kappa
        x = 2 * np.sqrt(b * s)
        return x * iv(1, x) / (2 * b * kappa * iv(0, x))
    k = np.sqrt(relative_mev / kappa)
    x = s * k
    if ch == 2:
        f = spherical_jn(ell, x)
        return s * f / (kappa * (f + x * spherical_jn(ell, x, derivative=True)))
    mp = mpmath.mp.clone()
    mp.dps = 40
    eta = float(fb.CHARGE[ch]) / (2 * kappa * k)

    def regular(r):
        return mp.coulombf(ell, float(eta), r)

    return float(
        regular(mp.mpf(float(x))) / (float(k) * kappa * mp.diff(regular, mp.mpf(float(x))))
    )


@pytest.mark.parametrize("j", [0, 2])
def test_analytic_free_solution_after_subtracting_tails(j):
    # At 26 fm the finite 18-width Gram has an inverse condition near 1e-15.
    # Width error dominates this comparison to continuum regular solutions.
    s = 26.0
    interior = _free(j)
    data = paired_match.cut(interior, s)
    indices = np.arange(len(paired_basis.widths()))
    selected = paired_match.select(j, data, indices, indices)
    bd, info = paired_match.solve(j, s, selected)
    assert not info["norm_failure"] and not info["energy_failure"]
    assert info["norm_pivot"] > 0 and info["energy_pivot"] > 0
    expected = 2 * interior.energies[0] - interior.energies[1:]
    np.testing.assert_allclose(bd.release, expected, rtol=5e-16, atol=0)
    for energy in (0.0, shifted.LIMIT):
        g = np.linalg.inv(bd.derivative(energy))
        np.testing.assert_array_equal(g, np.diag(g.diagonal()))
        for index, ch in enumerate(bd.channels):
            release = bd.release[ch - 1] if ch else 0.0
            exact = _regular(ch, j if ch else 0, release + energy, s)
            assert g[index, index] == pytest.approx(exact, rel=5e-6, abs=0)
    # Independently index a different collection for the entrance and the
    # exit channels, including a permutation and the very last index.
    entry, products = [17, 6], [5, 1, 14]
    a, g, release = paired_match.select(j, data, entry, products)
    ids = entry + [k * len(indices) + i for k in range(1, 3 + j) for i in products]
    np.testing.assert_array_equal(a, data[0][:, ids][:, :, ids])
    np.testing.assert_array_equal(g, data[1][ids])
    np.testing.assert_array_equal(release, data[2])
    for bad in ([], [0, 0], [len(indices)], [-1]):
        with pytest.raises(ValueError, match="selection"):
            paired_match.select(j, data, entry, bad)
    with pytest.raises(ValueError, match="radius"):
        paired_match.cut(interior, 0.0)


def _words(a):
    return np.stack((a, np.zeros_like(a)), axis=-1)


def test_series_by_block_triangular_inverse():
    """Compare with one 70-digit block-Toeplitz solve, including row pivoting."""
    n, p, count = 5, 3, 6
    rng = np.random.default_rng(4811)
    h = rng.normal(size=(count, n, n))
    h = (h + h.transpose(0, 2, 1)) * 0.01
    # The leading matrix is singular if low words are ignored. Preserve a
    # well-scaled response by using tiny edge elements on the nearly null mode.
    h[0] = np.array(
        [[0, 0, 2, 0, 0], [0, 0, 1, 0, 0], [2, 1, 3, 0, 0], [0, 0, 0, 0, 1], [0, 0, 0, 1, 2]]
    )
    h[1:, :2, :] *= 1e-10
    h[1:, :, :2] *= 1e-10
    a = _words(np.stack([np.eye(n), 2 * np.eye(n), *h]))
    tiny = 2.0**-62
    # Use a low word on a nonzero diagonal, arranged so that exactly one
    # singular combination is lifted at this scale.
    a[2, :2, :2, 0] = np.array([[4, 2], [2, 1]])
    a[2, 1, 1, 1] = tiny
    g = _words(rng.normal(size=(n, p)))
    g[:2] *= 1e-10
    g[:, :, 1] = g[:, :, 0] * (2.0**-56)
    result, diag = paired_match.solve(0, 27.0, (a, g, np.array([4.0, 3.0])))
    assert not diag["norm_failure"] and not diag["energy_failure"]
    mp = mpmath.mp.clone()
    mp.dps = 70

    def wide(x):
        return mp.matrix(x[..., 0].tolist()) + mp.matrix(x[..., 1].tolist())

    t = mp.zeros(count * n)
    for i in range(count):
        for k in range(i + 1):
            t[i * n : (i + 1) * n, k * n : (k + 1) * n] = wide(a[2 + i - k])
    edge = wide(g)
    x = (t**-1)[:, :n] * edge
    assert result.coefficients.shape == (count, p, p)
    for k, actual in enumerate(result.coefficients):
        exact = edge.T * x[k * n : (k + 1) * n, :]
        ref = np.array(exact.tolist(), dtype=float)
        np.testing.assert_allclose(actual, ref, rtol=5e-12, atol=np.max(abs(ref)) * 1e-13)
    # A truly singular collision matrix must be rejected even for SPD checks.
    a[2] = 0.0
    with pytest.raises(ArithmeticError, match="singular"):
        paired_match.solve(0, 27.0, (a, g, np.array([4.0, 3.0])))


@pytest.mark.parametrize("form,name", [(0, "norm"), (1, "energy")])
def test_screening_uses_the_low_word(form, name):
    n = 3
    a = _words(np.array([np.eye(n), np.eye(n), np.eye(n), -np.eye(n)]))
    g = _words(np.eye(n))
    a[form, :2, :2, 0] = 1.0
    tiny = 2.0**-72
    selected = a, g, np.array([4.0, 3.0])
    for sign in (-1.0, 0.0, 1.0):
        a[form, 1, 1, 1] = sign * tiny
        before = a.copy()
        response, info = paired_match.solve(0, 26.0, selected)
        if sign <= 0:
            assert response is None and info[name + "_failure"] == 2
            assert info[name + "_pivot"] == sign * tiny
        else:
            assert response is not None and info[name + "_failure"] == 0
            assert info[name + "_pivot"] == tiny
        np.testing.assert_array_equal(a, before)


def test_invalid_arrays_rejected_before_native_solves():
    a = _words(np.array([np.eye(3)] * 4))
    edge, release = _words(np.eye(3)), np.array([4.0, 3.0])
    for bad in (a[:1], a[..., :1], a[:, :, :2], a.astype(np.float32)):
        with pytest.raises(ValueError, match="stack"):
            paired_match.check(bad)
    for bad in (edge[:2], edge[..., :1], edge.astype(np.float32)):
        with pytest.raises(ValueError, match="boundary"):
            paired_match.solve(0, 26.0, (a, bad, release))


def test_independent_product_radius_changes_only_exit_blocks():
    j = 2
    u = _free(j)
    n = len(paired_basis.widths())
    a, g, q = paired_match.cut(u, 31)
    b, h, r = paired_match.cut(u, 26)
    ab, gh, qr = paired_match.cut(u, 31, product_start=26)
    np.testing.assert_array_equal(q, r)
    np.testing.assert_array_equal(q, qr)
    np.testing.assert_array_equal(ab[:, :n, :], a[:, :n, :])
    np.testing.assert_array_equal(ab[:, n:, :], b[:, n:, :])
    np.testing.assert_array_equal(gh[:n], g[:n])
    np.testing.assert_array_equal(gh[n:], h[n:])
