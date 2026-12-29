"""Compare residuals with exact rational arithmetic, including sub-ulp energy shifts."""

import os
import shutil
from fractions import Fraction

import numpy as np
import pytest

from cf import precision

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="building kernels requires C++17"
)


@pytest.mark.parametrize("m", [1, 2, 3, 4, 5, 8])
def test_two_word_residual(m):
    rng = np.random.default_rng(1200 + m)
    h, n = rng.normal(size=(2, 7, 11))
    energy = 40e-6
    x = rng.normal(size=(11, m))
    dx = rng.normal(size=(11, m)) * 1e-17
    rhs = (h - energy * n) @ x
    hi, lo, norm = precision._residual(h, n, energy, x, dx, rhs, 3)
    assert norm == pytest.approx(np.linalg.norm(h - energy * n, np.inf))
    # The ordinary matrix product gives a zero residual. Rational arithmetic
    # measures every term with the exact bits of the binary64 inputs.
    assert abs(hi).max() > 1e-16
    for i, j in np.ndindex(hi.shape):
        exact = Fraction(rhs[i, j]) - sum(
            (Fraction(h[i, k]) - Fraction(energy) * Fraction(n[i, k]))
            * (Fraction(x[k, j]) + Fraction(dx[k, j]))
            for k in range(len(x))
        )
        assert abs(Fraction(hi[i, j]) + Fraction(lo[i, j]) - exact) < 1e-29
    if m == 5:
        # Verify that parallel work does not reorder a single dot product.
        serial = precision._residual(h, n, energy, x, dx, rhs, 1)
        np.testing.assert_array_equal(serial[0], hi)
        np.testing.assert_array_equal(serial[1], lo)


def test_sub_ulp_shift(monkeypatch):
    delta = 2.0**-26
    energy = 2.0**-58
    h = np.array([[1.0, 1.0], [1.0, 1.0 + delta]])
    n = np.eye(2)
    s = np.array([[1.0, -1.0]])
    assert np.array_equal(h - energy * n, h)
    # The scalar boundary response equals det(A) / (A11 + A22 + 2 A12).
    e = Fraction(energy)
    y = Fraction(delta)
    target = float((y - (2 + y) * e + e**2) / (4 + y - 2 * e))
    raw, _ = precision.refine(h, n, s, energy, iterations=0)
    assert abs(raw.item() / target - 1) > 4e-10
    for _ in range(2):
        refined, diag = precision.refine(h, n, s, energy)
        assert refined.item() == target
        assert 0 < diag["solve_rcond"] < 1e-7
        assert diag["initial_residual"] > 4e-10
        assert diag["refined_residual"] < 1e-21
        assert diag["refined_backward_error"] < 1e-29
        assert diag["last_derivative_change"] < 1e-17
        # Exercise the LU fallback used on earlier SciPy releases.
        monkeypatch.delattr(precision.lapack, "dsytrs", raising=False)


@pytest.mark.parametrize("channels", [3, 5])
def test_external_whitened_solve(channels):
    rng = np.random.default_rng(channels)
    d = 16
    e = 40e-6
    rot = np.linalg.qr(rng.normal(size=(d, d)))[0]
    scale = np.geomspace(0.2, 1.0, d)
    values = np.linspace(-4, 4, d)
    n = np.diag(scale**2)
    t = rot / scale[:, None]
    h = ((scale[:, None] * rot) * values) @ (scale[:, None] * rot).T
    h = (h + h.T) / 2
    s = rng.normal(size=(channels, d))
    calls = []

    def correction(rhs):
        calls.append(rhs.shape)
        # Deliberately perturb this preconditioner to test actual refinement.
        return (1 + 1e-6) * t @ ((t.T @ rhs) / (values - e)[:, None])

    dmat, info, x = precision.refine(
        h, n, s, energy=e, jobs=2, correction=correction, return_response=True
    )
    assert calls == [(d, channels)] * 4
    assert info["solve_rcond"] == 0
    assert info["initial_residual"] == pytest.approx(1e-6, rel=1e-6)
    assert info["refined_residual"] < 1e-22
    assert info["refined_backward_error"] < 1e-22
    assert info["derivative_change"] > 5e-7
    assert info["last_derivative_change"] < 1e-16
    assert info["derivative_asymmetry"] < 1e-20
    expected = np.linalg.solve(h - e * n, s.T)
    np.testing.assert_allclose(x, expected, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(dmat, np.linalg.inv(s @ expected), rtol=1e-12, atol=1e-12)
    independent, _ = precision.refine(h, n, s)
    np.testing.assert_allclose(dmat, independent, rtol=1e-15, atol=1e-15)


def test_guardrails():
    eye = np.eye(3)
    for args in [(eye[:2], eye, eye), (eye, eye, eye[:, :2]), (eye, eye, eye * np.nan)]:
        with pytest.raises(ValueError):
            precision.refine(*args)
    with pytest.raises(ValueError):
        precision.refine(eye, eye, eye, correction=lambda rhs: rhs[:1])
    with pytest.raises(ValueError):
        precision.refine(eye, eye, eye, jobs=0)
    with pytest.raises(ValueError):
        precision.refine(eye, eye, eye, iterations=-1)
    with pytest.raises(np.linalg.LinAlgError):
        precision.refine(eye, eye, eye, energy=1.0)
    with pytest.raises(np.linalg.LinAlgError):
        precision.refine(eye, eye, eye, correction=lambda rhs: rhs * 0.0)


def test_wide_panels_match_individual_residuals_bit_for_bit():
    from cf import precision

    rng = np.random.default_rng(2204)
    h, n = (rng.standard_normal((13, 27)) for _ in range(2))
    x, dx = (rng.standard_normal((27, 79)) for _ in range(2))
    dx *= 1e-16
    rhs = rng.standard_normal((13, 79))
    result = precision._residual(h, n, 0.723, x, dx, rhs, 2)
    for i in range(0, 79, 5):
        s = slice(i, i + 5)
        narrow = precision._residual(
            h, n, 0.723, x[:, s].copy(), dx[:, s].copy(), rhs[:, s].copy(), 1
        )
        for a, b in zip(result[:2], narrow[:2], strict=True):
            np.testing.assert_array_equal(a[:, s], b)
        assert result[2] == narrow[2]
