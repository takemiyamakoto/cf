"""Full-dimensional signed preconditioning, including 2x2 pivots and indefinite tails."""

import os
import shutil

import numpy as np
import pytest
from scipy.linalg import block_diag

from cf import precision, signature


@pytest.mark.parametrize("width", [3, 12, 60])
def test_signed_prefixes(width):
    rng = np.random.default_rng(22)
    a = rng.normal(size=(64, 64))
    h = a + a.T
    n = np.eye(64)
    stops = (5, 8, 34, 64)
    solver = signature.factor(h, n, iter(stops), block=width)
    for end in stops:
        rhs = rng.normal(size=(end, 5))
        x = solver.solve(rhs)
        g = h[:end, :end] - signature.ENERGY * n[:end, :end]
        np.testing.assert_allclose(g @ x, rhs, rtol=2e-10, atol=2e-10)
        np.testing.assert_allclose(solver.solve(rhs[:, 0]), x[:, 0], rtol=2e-10, atol=2e-10)
        q = solver.transform(np.eye(end))
        np.testing.assert_allclose(q.T, solver.transform(np.eye(end), True), atol=2e-11)
        diagonal = np.diag(solver.signs[:end])
        np.testing.assert_allclose(q @ g @ q.T, diagonal, rtol=2e-10, atol=2e-10)
        stats = solver.stats(end)
        assert stats["dimension"] == end
        assert stats["negative_modes"] == np.count_nonzero(np.linalg.eigvalsh(g) < 0)
        assert solver.check(h, n, end) < 1e-10


def test_singular_artificial_boundary_and_late_negative_modes():
    # At row 3 a 1x1 pivot would be singular. Merging to include row 4
    # permits an indefinite 2x2 pivot. Additional negative pivots follow.
    h = block_diag(np.diag([3.0, 2.0]), [[0.0, 1.0], [1.0, 0.0]], np.diag([-2.0, -3.0]))
    n = np.eye(len(h))
    f = signature.factor(h, n, [2, 4, 6], energy=0, block=1)
    assert [f.stats(k)["negative_modes"] for k in f.stops] == [0, 1, 3]
    assert f.stats(4)["two_by_two"] == 1
    np.testing.assert_allclose(f.solve(np.eye(6)), np.linalg.inv(h), atol=1e-14)
    # A requested prefix cannot be bypassed.
    with pytest.raises(np.linalg.LinAlgError, match="prefix ending at 3"):
        signature.factor(h, n, [3, 6], energy=0)


def test_equilibration_and_tiny_modes():
    h = np.diag([1e8, -1.0, 1.0e-12, -1e-20, 1.0])
    n = np.diag(abs(h.diagonal()))
    f = signature.factor(h, n, [3, 5], energy=0, block=2)
    t = f.transform(np.eye(5))
    assert np.linalg.cond(h) > 1e25
    assert np.linalg.cond(t @ h @ t.T) < 1 + 1e-12
    assert f.stats(5)["scaling_span"] > 1e12
    np.testing.assert_allclose(f.solve(h), np.eye(5), atol=1e-15)


@pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="building kernels requires C++17"
)
def test_refined_signed_prefix():
    rng = np.random.default_rng(971)
    a = rng.normal(size=(70, 70))
    h = a + a.T
    n = np.eye(70)
    source = rng.normal(size=(3, 70))
    f = signature.factor(h, n, [35, 70], block=7)
    for k in f.stops:
        s = source[:, :k]
        d, stats = precision.refine(h[:k, :k], n[:k, :k], s, correction=f.solve)
        direct, _ = precision.refine(h[:k, :k], n[:k, :k], s)
        np.testing.assert_allclose(d, direct, rtol=1e-12, atol=1e-12)
        assert stats["refined_residual"] < 1e-22
        assert stats["derivative_asymmetry"] < 1e-21


def test_validation():
    eye = np.eye(3)
    for stops in ([], [2], [0, 3], [1, 1, 3], [2, 1, 3]):
        with pytest.raises(ValueError):
            signature.factor(eye, eye, stops)
    with pytest.raises(ValueError):
        signature.factor(eye, eye, [3], block=0)
    with pytest.raises(ValueError):
        signature.factor(eye, np.triu(np.ones_like(eye)), [3])
    f = signature.factor(eye, eye, [3])
    with pytest.raises(ValueError):
        f.solve(np.eye(2))
    with pytest.raises(ValueError):
        f.check(eye, eye, 3, vectors=0)
