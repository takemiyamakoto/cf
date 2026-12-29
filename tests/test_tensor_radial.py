"""Independent radial checks for the J=2⁺ channel calculation."""

import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.special import iv, kv, kvp, spherical_jn, spherical_yn

from cf import four_body as fb
from cf import tensor_radial as radial


def test_entrance_radial_convention():
    widths = np.geomspace(0.008, 2.5, 10)
    for a, b in zip(radial.direct(widths, 0, 0), fb._direct(widths), strict=True):
        np.testing.assert_array_equal(a, b)
    new = radial.project(35.0, widths, 0, 0, 30, 6.0, 1e-8)
    old = fb._project(widths, 35.0, 30, 6.0, 1e-8)
    for a, b in zip(new, old, strict=True):
        np.testing.assert_allclose(a, b)


def test_direct_d_gaussians():
    widths = np.geomspace(0.008, 2.5, 7)

    def integrand(r):
        g = r**3 * np.exp(-widths * r**2 / 2)
        dg = g * (3 / r - widths * r)
        n = np.outer(g, g)
        return np.array([n, np.outer(dg, dg) + 6 * n / r**2, n / r])

    moments, _ = quad_vec(integrand, 0, np.inf, epsrel=1e-13)
    scale = np.sqrt(moments[0].diagonal())
    for channel in range(3):
        direct = radial.direct(widths, channel, 2)
        np.testing.assert_allclose(direct, moments / np.outer(scale, scale), rtol=1e-11)


def test_regular_d_waves_and_projection():
    widths = np.geomspace(0.01, 2.0, 8)
    r, sigma = 32.0, 6.5
    n, kinetic, coul, edge, x, rank = radial.project(r, widths, 1, 2, 32, sigma, 1e-9)
    assert rank == len(widths)
    np.testing.assert_allclose(n, np.eye(len(n)), atol=2e-11)
    # The surface Green function returns u(R)/u'(R) in units κ=1.
    b = fb.CHARGE[1] / fb.KAPPA[1]
    z = 2 * np.sqrt(b * r)
    regular = 3 / r + np.sqrt(b / r) * iv(6, z) / iv(5, z)
    assert 1 / (edge @ np.linalg.solve(kinetic + b * coul, edge)) == pytest.approx(
        regular, rel=1e-10
    )
    k = np.sqrt(3.26 / fb.KAPPA[2])
    regular = 1 / r + k * spherical_jn(2, k * r, derivative=True) / spherical_jn(2, k * r)
    assert 1 / (edge @ np.linalg.solve(kinetic - k**2 * n, edge)) == pytest.approx(
        regular, rel=1e-10
    )

    # Check the weighted Gaussian normal equations for the lowest polynomial.
    def residual(s):
        g = np.sqrt(16 * widths**3.5 / (15 * np.sqrt(np.pi))) * s**3 * np.exp(-widths * s**2 / 2)
        return g * (g @ x[:, 0] - np.sqrt(7 / r) * (s / r) ** 3) * np.exp(-0.5 * (s / sigma) ** 2)

    np.testing.assert_allclose(quad_vec(residual, 0, r)[0], 0, atol=1e-13)


def _charged_d(radius, energy):
    # Rotate the Tricomi integral in W_{-iη,5/2}(-2ikr). The outgoing solution
    # is proportional to exp(ikr) (2kr)^(-2) j0, with j0 differentiated below.
    k = np.sqrt(energy / fb.KAPPA[1])
    eta = fb.CHARGE[1] / (2 * k * fb.KAPPA[1])

    def integrand(u):
        z = 2 * k * radius + 1j * u
        return np.exp(-u + 1j * eta * np.log(1j * u / z)) * u**2 * np.array([z**2, z])

    (j0, j1), _ = quad_vec(integrand, 0, np.inf, epsrel=1e-12)
    return 1j * k - 2 / radius + 2 * k * (2 - 1j * eta) * j1 / j0


@pytest.mark.parametrize("radius", [8.0, 40.0, 48.0])
def test_outgoing_d(radius):
    energies = np.array([[[1.3, 1.7], [4.0, 3.26], [8.0, 7.0]]])
    out = radial.outgoing(radius, energies)
    assert out.shape == energies.shape
    for row, (ep, en) in zip(out[0], energies[0], strict=True):
        k = np.sqrt(en / fb.KAPPA[2])
        z = k * radius
        h = spherical_jn(2, z) + 1j * spherical_yn(2, z)
        dh = spherical_jn(2, z, derivative=True) + 1j * spherical_yn(2, z, derivative=True)
        expected = [_charged_d(radius, ep), 1 / radius + k * dh / h]
        np.testing.assert_allclose(row, expected, rtol=0, atol=2e-11)
        np.testing.assert_allclose(radial.outgoing(radius, [ep, en]), expected, rtol=0, atol=2e-11)


@pytest.mark.parametrize("radius", [8.0, 40.0, 48.0])
def test_dd_threshold(radius):
    b = fb.CHARGE[0] / fb.KAPPA[0]
    z = 2 * np.sqrt(b * radius)
    expected = 1 / (2 * radius) + np.sqrt(b / radius) * kvp(5, z) / kv(5, z)
    assert radial.dd_limit(radius) == pytest.approx(expected, rel=1e-13)


@pytest.mark.parametrize("radius", [8.0, 40.0, 48.0])
def test_dd_shift(radius):
    from scipy.integrate import solve_ivp

    b = fb.CHARGE[0] / fb.KAPPA[0]
    energy = np.array([[0, 1e-9, 1e-8], [1e-6, 1e-5, 1e-4]])
    slope = radial.dd_slope(radius, energy)
    assert slope.shape == energy.shape
    assert radial.dd_slope(radius, 0) == radial.dd_limit(radius)
    assert slope[0, 0] == pytest.approx(radial.dd_limit(radius), abs=1e-14)
    assert np.all(np.diff(slope.ravel()) > 0)
    # Deep in the Coulomb barrier the uncertain starting value at 1500 fm
    # has exponentially small influence on the inward-propagated derivative.
    far = 1500.0
    ode = solve_ivp(
        lambda r, h: b / r + 6 / r**2 - energy.ravel() / fb.KAPPA[0] - h**2,
        (far, radius),
        np.full(energy.size, radial.dd_limit(far)),
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    assert ode.success
    np.testing.assert_allclose(slope.ravel(), ode.y[:, -1], rtol=0, atol=2e-12)
    with pytest.raises(ValueError):
        radial.dd_slope(radius, -1e-6)
