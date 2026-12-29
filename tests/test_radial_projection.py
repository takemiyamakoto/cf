"""Independent integrals and exact regular solutions for the open radial basis."""

import mpmath
import numpy as np
import pytest
from scipy.special import eval_jacobi, gamma, iv, roots_legendre, spherical_jn

from cf import four_body as fb
from cf import radial_projection as radial
from cf import tensor_radial as gaussian

WIDTHS = 1 / np.geomspace(0.60, 12.0, 15) ** 2


@pytest.mark.parametrize("channel,ell,order", [(0, 0, 40), (1, 2, 64), (2, 0, 64), (2, 2, 40)])
def test_galerkin_forms_and_overlap(channel, ell, order):
    radius = 40.0
    f, k, edge, projection = radial.project(WIDTHS, channel, ell, order)
    x, w = roots_legendre(240)
    t = (x[:, None] + 1) / 2
    r = radius * t
    w = w * (radius / 2)
    j = np.arange(order)
    a = ell + 1
    b = 2 * a
    p = eval_jacobi(j, 0, b, x[:, None])
    dp = np.zeros_like(p)
    dp[:, 1:] = (j[1:] + b + 1) * eval_jacobi(j[1:] - 1, 1, b + 1, x[:, None])
    c = np.sqrt((2 * j + b + 1) / radius)
    u = c * t**a * p
    du = c * t**ell * (a * p + t * dp) / radius
    potential = fb.CHARGE[channel] / r + ell * a * fb.KAPPA[channel] / r**2
    h = fb.KAPPA[channel] * ((du.T * w) @ du) + (u.T * w) @ (potential * u)
    np.testing.assert_array_equal(edge, c)
    np.testing.assert_allclose((u.T * w) @ u, f, rtol=0, atol=2e-11)
    np.testing.assert_array_equal(k, k.T)
    np.testing.assert_allclose(h, k, rtol=3e-10, atol=3e-10)

    # Integrate the test function only up to R. The Gaussian norm includes
    # the entire tail, which is appreciable at R for the most diffuse widths.
    power = ell + 1.5
    g = np.sqrt(2 * WIDTHS**power / gamma(power)) * r**a * np.exp(-WIDTHS * r**2 / 2)
    gram = (2 * np.sqrt(np.multiply.outer(WIDTHS, WIDTHS)) / np.add.outer(WIDTHS, WIDTHS)) ** power
    cross = (g.T * w) @ u
    np.testing.assert_allclose(gram @ projection, cross, rtol=0, atol=2e-12)
    assert np.max(abs(((g.T * w) @ g) @ projection - cross)) > 1e-6

    # Test the independent energy projection directly in the first-derivative
    # form. A diffuse Gaussian has a nonzero derivative at the open surface.
    shift = 35.0 - (4.02 if channel == 1 else 3.29 if channel == 2 else 0.0)
    energy_map = radial.energy_project(WIDTHS, channel, ell, order, shift, radius)
    mass, kin, coul = gaussian.direct(WIDTHS, channel, ell)
    metric = shift * mass + fb.KAPPA[channel] * kin + fb.CHARGE[channel] * coul
    dg = (a / r - r * WIDTHS) * g
    target = ((g.T * w) @ ((shift + potential) * u)) + fb.KAPPA[channel] * ((dg.T * w) @ du)
    np.testing.assert_allclose(metric @ energy_map, target, rtol=1e-8, atol=1e-8)
    assert np.linalg.norm(energy_map - projection) > 0.1

    # For a unit imposed slope the inverse surface response equals κ u'/u.
    if channel == 2:
        energy = 3.26
        wave = np.sqrt(energy / fb.KAPPA[channel])
        z = wave * radius
        slope = 1 / radius + wave * spherical_jn(ell, z, derivative=True) / spherical_jn(ell, z)
    else:
        energy = 0.0
        charge = fb.CHARGE[channel] / fb.KAPPA[channel]
        z = 2 * np.sqrt(charge * radius)
        slope = a / radius + np.sqrt(charge / radius) * iv(b, z) / iv(b - 1, z)
    derivative = 1 / (edge @ np.linalg.solve(k - energy * f, edge))
    assert derivative == pytest.approx(fb.KAPPA[channel] * slope, rel=1e-10)


def test_sensitive_projection_and_cache():
    # An independent solve for u_0 in a nearly singular Gaussian metric.
    # A double precision Gram solve loses several digits for these widths.
    widths = np.r_[WIDTHS, np.sqrt(WIDTHS[7] * WIDTHS[8])]
    radius = 25.0
    mp = mpmath.mp.clone()
    mp.dps = 64
    r = mp.mpf(radius)
    w = list(map(mp.mpf, map(float, widths)))
    gram = mp.matrix([[(2 * mp.sqrt(x * y) / (x + y)) ** 1.5 for y in w] for x in w])
    rhs = []
    for x in w:
        # Integral of r² exp(-x r²/2) by parts.
        z = mp.sqrt(x / 2)
        integral = (mp.sqrt(mp.pi) * mp.erf(r * z) / (2 * z) - r * mp.exp(-x * r**2 / 2)) / x
        rhs.append(2 * mp.sqrt(3 * mp.pi / r**3) * (x / mp.pi) ** 0.75 * integral)
    expected = np.array(list(mp.lu_solve(gram, rhs)), float)
    *_, projection = radial.project(widths, 0, 0, 40, radius)
    np.testing.assert_allclose(projection[:, 0], expected, rtol=2e-14, atol=1e-15)
    projection[:] = np.nan
    *_, new = radial.project(widths, 2, 0, 64, radius)
    np.testing.assert_allclose(new[:, 0], expected, rtol=2e-14, atol=1e-15)


@pytest.mark.parametrize(
    "args",
    [
        ([1, 1], 0, 0, 8),
        ([0.1], 3, 0, 8),
        ([0.1], 1, 1, 8),
        ([0.1], 2, 2, 8, np.inf),
        ([0.1], 0, 0, 0),
        ([0.1], 0, 0, 8.5),
    ],
)
def test_bad_parameters(args):
    with pytest.raises(ValueError):
        radial.project(*args)


@pytest.mark.parametrize("shift", [-1.0, 0.0, np.inf, np.nan])
def test_bad_shift(shift):
    with pytest.raises(ValueError, match="shift"):
        radial.energy_project(WIDTHS, 1, 2, 40, shift)
