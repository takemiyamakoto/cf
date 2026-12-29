"""Independent constrained projections and two-leg radial pencil tests."""

import os
import shutil
from dataclasses import replace

import mpmath
import numpy as np
import pytest
from scipy.linalg import block_diag
from test_paired_match import _free

from cf import paired_basis, paired_match, shifted
from cf import restricted_match as rm

native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="two-word contractions require C++17",
)


@pytest.fixture(scope="module", params=(0, 2))
def free(request):
    return _free(request.param)


def _reference(mp, ell, radius, rank, index):
    """Constrained least squares via multipliers and analytic incomplete gamma."""
    w = [mp.mpf(float(v)) for v in paired_basis.widths()]
    n = len(w)
    p = ell + mp.mpf("1.5")
    # Test the tail against each primitive. The moment constraints on the
    # projected coefficients enforce cancellation of the first n-rank powers.
    m = n - rank
    system, rhs = mp.zeros(n + m), mp.zeros(n + m, 1)
    for i, a in enumerate(w):
        for j, b in enumerate(w):
            system[i, j] = (2 * mp.sqrt(a * b) / (a + b)) ** p
        z = (a + w[index]) * radius**2 / 2
        rhs[i] = system[i, index] * mp.gammainc(p, z, mp.inf, regularized=True)
        for k in range(m):
            system[i, n + k] = system[n + k, i] = a ** (p / 2 + k)
    tail = mp.lu_solve(system, rhs)
    return mp.eye(n)[:, index] - tail[:n, :]


@pytest.mark.parametrize("ell,rank,index", [(0, 3, -1), (2, 3, -2), (0, 18, -2), (2, 18, -1)])
def test_constrained_projection_against_multiplier_solve(ell, rank, index):
    mp = mpmath.mp.clone()
    mp.dps = 115
    original = mpmath.mp.dps
    n = len(paired_basis.widths())
    hi, lo = rm.transform(ell, 26, rank)
    expected = _reference(mp, ell, 26, rank, n + index)
    actual = mp.matrix(hi[:, index].tolist()) + mp.matrix(lo[:, index].tolist())
    assert mp.norm(actual - expected) < mp.mpf("2e-28") * mp.norm(expected)
    assert mpmath.mp.dps == original


@pytest.mark.parametrize("ell", [0, 2])
def test_rank_and_radius_limits(ell):
    n = len(paired_basis.widths())
    for radius, rank in [(26, 0), (4000, n)]:
        hi, lo = rm.transform(ell, radius, rank)
        np.testing.assert_array_equal(hi, np.eye(n))
        np.testing.assert_array_equal(lo, np.zeros_like(hi))
    # At full rank the map is M^-1 M_inside. An almost zero interior
    # leaves none of the initial functions in this projected span.
    assert np.max(abs(rm.transform(ell, 1.0e-12, n)[0])) < 1.0e-23
    rm.transform(ell, 26, 1)
    for rank in (-1, n + 1, 0.25, 1.0, False, True, np.bool_(True)):
        with pytest.raises(ValueError):
            rm.transform(ell, 26, rank)
    for radius in (0.0, -1.0, np.nan, np.inf):
        with pytest.raises(ValueError):
            rm.transform(ell, radius, 1)
    with pytest.raises(ValueError):
        rm.transform(1, 26, 1)


def test_free_residuals_and_exact_zero_rank(free):
    delta = rm.residuals(free)
    assert len(delta) == 2 + len(free.coefficients)
    assert max(np.max(abs(word)) for pair in delta for word in pair) < 2.0e-28
    reduced = rm.apply(free, 31, 0, product_start=26)
    full = paired_match.cut(free, 31, product_start=26)
    for a, b in zip(reduced, full, strict=True):
        np.testing.assert_array_equal(a, b)
    with pytest.raises(ValueError):
        rm.residuals(replace(free, coefficients=free.coefficients[:1]))
    with pytest.raises(ValueError):
        rm.residuals(replace(free, forms=[tuple(w[:-1] for w in free.forms[0]), free.forms[1]]))
    with pytest.raises(ValueError):
        rm.apply(free, 31, 0.0)
    with pytest.raises(ValueError):
        rm.apply(free, 31, 2, delta=delta[:-1])


@native
def test_nonlocal_both_legs_and_center(free):
    n = len(paired_basis.widths())
    rank = 3
    # Perturb only cross-channel blocks. The free primitive matrix is zero
    # there, so there is no rounding ambiguity when creating the example.
    terms = [tuple(w.copy() for w in pair) for pair in (*free.forms, *free.coefficients)]
    p, q = n - 1, (free.j + 3) * n - 2
    for i, (hi, lo) in enumerate(terms):
        hi[p, q] = hi[q, p] = (-0.5) ** i
        lo[p, q] = lo[q, p] = (-0.5) ** i * 2.0**-57
    source = replace(free, forms=tuple(terms[:2]), coefficients=terms[2:])
    delta = rm.residuals(source)
    for i, (hi, lo) in enumerate(delta):
        assert hi[p, q] == hi[q, p] == (-0.5) ** i
        assert lo[p, q] == lo[q, p] == (-0.5) ** i * 2.0**-57
    # Changing just the subtraction center shifts the constant term by
    # the free norm times the energy change and leaves the rest alone.
    change = rm.residuals(source, center=0.0)
    np.testing.assert_allclose(
        change[2][0] - delta[2][0], -shifted.ENERGY * free.forms[0][0], rtol=1.0e-14, atol=0
    )
    a, g, release = rm.apply(source, 31, rank, product_start=26, delta=delta)
    ref, edge, energies = paired_match.cut(free, 31, product_start=26)
    np.testing.assert_array_equal(g, edge)
    np.testing.assert_array_equal(release, energies)
    maps = [rm.transform(0, 31, rank)] + [rm.transform(free.j, 26, rank)] * (free.j + 2)
    t = block_diag(*(pair[0] for pair in maps))
    expected = np.outer(t[p], t[q]) + np.outer(t[q], t[p])
    for i, b in enumerate(a):
        np.testing.assert_allclose(
            b[..., 0] - ref[i, ..., 0], expected * (-0.5) ** i, rtol=1.0e-13, atol=1.0e-22
        )
        np.testing.assert_array_equal(b, b.transpose(1, 0, 2))
    # On a nonzero rearrangement entry the low word must survive as well.
    mp = mpmath.mp.clone()
    mp.dps = 70
    i, k = np.unravel_index(np.argmax(abs(expected)), expected.shape)

    def value(pair, r, c):
        return mp.mpf(float(pair[0][r, c])) + mp.mpf(float(pair[1][r, c]))

    transposed = list(zip(*maps, strict=True))
    whole = tuple(block_diag(*parts) for parts in transposed)
    cross = value(whole, p, i) * value(whole, q, k) + value(whole, q, i) * value(whole, p, k)
    for term, (hi, lo) in enumerate(terms):
        approx = mp.mpf(float(a[term, i, k, 0])) + mp.mpf(float(a[term, i, k, 1]))
        exact = value((hi, lo), p, q) * cross
        assert abs(approx / exact - 1) < mp.mpf("1e-28")


@native
def test_uncoupled_direct_response_unchanged(free):
    interior = paired_match.cut(free, 26)
    restricted = rm.apply(free, 26, 3)
    for x, y in zip(restricted, interior, strict=True):
        np.testing.assert_allclose(x, y, rtol=0, atol=1e-23)
