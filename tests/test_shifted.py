"""Shifted nuclear responses, boundary currents and portable archives."""

import os
import shutil

import numpy as np
import pytest

from cf import coupled, shifted, signature
from cf import four_body as fb
from cf import tensor_radial as radial

RELEASE = np.array([4.02475, 3.29452])
NATIVE = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="building kernels requires C++17"
)


def pencil(j):
    """Two negative modes and a non-orthogonal overlap in both spin sectors."""
    rng = np.random.default_rng(289 + j)
    m = j + 3
    size = m + 7
    h = np.diag(np.linspace(1.0, 6.0, size))
    h[-2:, -2:] = np.diag([-1.0, -2.0])
    h[0, 1:m] = h[1:m, 0] = np.linspace(0.07, 0.1, m - 1)
    h[:m, m:] = rng.normal(size=(m, 7)) * 0.04
    h[m:, :m] = h[:m, m:].T
    a = rng.normal(size=(size, size))
    n = np.eye(size) + (a @ a.T) * (0.2 / size)
    return h * 0.004, n, np.eye(m, size)


@NATIVE
@pytest.mark.parametrize("j", [0, 2])
def test_shifted_dense_moments_and_current(j):
    h, n, s = pencil(j)
    fac = signature.factor(h, n, [len(h)], block=4)
    boundary, diag = shifted.solve(h, n, s, RELEASE, fac, order=3)
    assert boundary.J == j
    assert diag["negative_modes"] == 2
    assert diag["refined_residual"] < 1e-20
    assert diag["current_residual"] < 1e-14
    assert diag["moment_flux_change"] < 1e-7
    assert len(boundary.coefficients) == 8
    test = shifted.perturb(h, n, s, boundary, fac, jobs=1)
    assert test["relative_derivative_change"] < 1e-12
    assert test["max_partial_current_change"] < 1e-11
    assert test["refined_residual"] < 1e-18
    # Recover every term by applying a separate dense solve per power,
    # without the bilinear moment recurrence used by the production solver.
    a = h - shifted.ENERGY * n
    x = np.linalg.solve(a, s.T)
    for term in boundary.coefficients:
        expected = s @ x
        assert np.linalg.norm(term - expected) < 1e-11 * np.linalg.norm(expected)
        x = np.linalg.solve(a, shifted.STEP * (n @ x))

    # Scalar, vector and batched energies include both endpoints and typical
    # crystal matching energies spanning the center of the expansion.
    grid = np.array([[0.0, 12e-6, 36.2e-6], [40e-6, 46.9e-6, 100e-6]])
    direct = np.array(
        [np.linalg.inv(s @ np.linalg.solve(h - e * n, s.T)) for e in grid.flat]
    ).reshape(*grid.shape, len(s), len(s))
    np.testing.assert_allclose(boundary.derivative(grid), direct, rtol=1e-12, atol=1e-16)
    error = []
    for count in (2, 4, 6, 8):
        partial = shifted.Response(j, 40.0, RELEASE, boundary.coefficients[:count])
        error.append(np.linalg.norm(partial.derivative(shifted.LIMIT) - direct[-1, -1]))
    assert np.all(np.diff(error) < 0)
    for energy in (0.0, shifted.LIMIT):
        check = shifted.endpoint(h, n, s, boundary, energy, 1)
        assert check["energy_ev"] == pytest.approx(energy * 1e6)
        assert check["derivative_error"] < 1e-12
        assert check["solve_rcond"] > 0

    # Impose the outgoing conditions in the *full* linear system instead
    # of eliminating product channels from the small surface derivative.
    loss, beta, amps = boundary.react(grid)
    slopes = (radial.outgoing if j else fb.outgoing)(boundary.radius, grid[..., None] + RELEASE)
    for i in np.ndindex(grid.shape):
        out = np.r_[0.0, np.tile(slopes[i], 1 + j // 2)]
        b = out * fb.KAPPA[boundary.channels]
        denomin = h - grid[i] * n - s.T @ np.diag(b) @ s
        wave = s @ np.linalg.solve(denomin, s[0])
        np.testing.assert_allclose(amps[i], wave[1:] / wave[0], rtol=5e-12, atol=1e-16)
        np.testing.assert_allclose(loss[i], 1 / (fb.KAPPA[0] * wave[0]), rtol=5e-12)
        expected = abs(wave[1:] / wave[0]) ** 2 * b[1:].imag / fb.KAPPA[0]
        np.testing.assert_allclose(beta[i], expected, rtol=5e-12, atol=0)
    assert np.all(beta > 0)
    np.testing.assert_allclose(beta.sum(axis=-1), -loss.imag, rtol=1e-12, atol=0)
    assert np.all(fb.threshold(boundary)[1] > 0)


@NATIVE
def test_reject_insufficient_order_and_incompatible_shift():
    h, n, s = pencil(0)
    f = signature.factor(h, n, [len(h)])
    with pytest.raises(ArithmeticError, match="unreliable"):
        shifted.solve(h, n, s, RELEASE, f, order=1)
    with pytest.raises(ValueError):
        shifted.solve(h, n, s, RELEASE, f, order=0)
    other = signature.factor(h, n, [len(h)], energy=1e-6)
    with pytest.raises(ValueError):
        shifted.solve(h, n, s, RELEASE, other)


def simple(j):
    h, n, s = pencil(j)
    x = np.linalg.solve(h - shifted.ENERGY * n, s.T)
    terms = np.array([s @ x, x.T @ (shifted.STEP * n) @ x])
    return shifted.Response(j, 40.0, RELEASE, (terms + terms.transpose(0, 2, 1)) / 2)


def test_response_archive(tmp_path):
    a, b = simple(0), simple(2)
    path = tmp_path / "shifted.npz"
    coupled.save(path, (a, b))
    with np.load(path, allow_pickle=False) as archive:
        assert "series0" in archive and "series2" in archive
        assert "e0" not in archive and "e2" not in archive
    for original, loaded in zip((a, b), coupled.load(path), strict=True):
        assert isinstance(loaded, shifted.Response)
        assert loaded.spinor and not loaded.fixed
        assert (loaded.J, loaded.radius) == (original.J, original.radius)
        np.testing.assert_array_equal(loaded.release, original.release)
        np.testing.assert_array_equal(loaded.coefficients, original.coefficients)
        np.testing.assert_array_equal(loaded.channels, original.channels)
        np.testing.assert_array_equal(loaded.products, original.products)
        energy = np.array([0.0, shifted.ENERGY, shifted.LIMIT])
        for x, y in zip(original.react(energy), loaded.react(energy), strict=True):
            np.testing.assert_array_equal(x, y)
    pole = coupled.Surface(2, 40.0, RELEASE, np.arange(1.0, 6.0), np.eye(5), spinor=True)
    with pytest.raises(ValueError, match="incompatible"):
        coupled.save(path, (a, pole))
    with pytest.raises(ValueError, match="incompatible"):
        coupled.save(path, (b, a))
    damaged = a.coefficients.copy()
    damaged[0, 0, 1] += 1
    np.savez(
        path,
        radius=a.radius,
        release=RELEASE,
        series0=damaged,
        series2=b.coefficients,
        window_mev=shifted.WINDOW,
    )
    with pytest.raises(ValueError):
        coupled.load(path)


def test_argument_validation():
    a = simple(0)
    for e in ([], np.nan, np.inf, -1.0e-12, [0.0, np.nextafter(shifted.LIMIT, np.inf)]):
        with pytest.raises(ValueError):
            a.derivative(e)
        with pytest.raises(ValueError):
            a.react(e)
    c = a.coefficients
    for j, radius, release, terms in (
        (1, 40.0, RELEASE, c),
        (0, 0.0, RELEASE, c),
        (0, np.inf, RELEASE, c),
        (0, 40.0, np.array([0.0, 1.0]), c),
        (0, 40.0, RELEASE[:1], c),
        (0, 40.0, RELEASE, c[0]),
        (0, 40.0, RELEASE, c[:1]),
        (0, 40.0, RELEASE, c[:, :2, :2]),
        (0, 40.0, RELEASE, c * np.nan),
    ):
        with pytest.raises(ValueError):
            shifted.Response(j, radius, release, terms)
