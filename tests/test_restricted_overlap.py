"""Reference checks for the scalar four-body overlap with two independent cuts."""

import mpmath
import numpy as np
import pytest
from scipy.special import gammainc, roots_legendre

from cf import cluster_ladder, solid, spinors
from cf import pionless as nn
from cf.restricted_overlap import channel_blocks, channel_overlap, scalar_overlap

EYE = np.eye(3) / 2


def test_radius_limits_and_redundant_cuts():
    n = scalar_overlap(EYE, EYE)
    u = ([1, 0, 0], 1.0)
    au = scalar_overlap(EYE, EYE, bra=u)
    assert n == 1
    assert float(au) == pytest.approx(gammainc(1.5, 0.5), rel=1e-14)
    assert scalar_overlap(EYE, EYE, ket=([1, 0, 0], 0)) == 0
    assert scalar_overlap(EYE, EYE, bra=u, ket=([-3, 0, 0], 6)) == au
    assert scalar_overlap(EYE, EYE, bra=u, ket=([0, 2, 0], 2)) == au * au


@pytest.mark.parametrize("rho", [0.45, -0.81, 0.971])
def test_joint_radii_against_radial_quadrature(rho):
    # In the scaled geometry the component variances are both unity.
    # Integrate the two radii explicitly after integrating the relative angle.
    delta = 1 - rho * rho
    x, y = 1.8, 1.1
    v = [rho, np.sqrt(delta), 0]
    val = scalar_overlap(EYE, EYE, bra=([1, 0, 0], x), ket=(v, y), digits=28)
    t, w = roots_legendre(64)
    r = x * (1 + t[:, None]) / 2
    s = y * (1 + t[None, :]) / 2

    def gaussian(sign):
        return np.exp(-(r * r + s * s + sign * 2 * rho * r * s) / (2 * delta))

    density = r * s * (gaussian(-1) - gaussian(1)) / (np.pi * rho * np.sqrt(delta))
    expected = x * y * (w @ density @ w) / 4
    assert float(val) == pytest.approx(expected, rel=3e-14, abs=0)
    assert float(val) > gammainc(1.5, x * x / 2) * gammainc(1.5, y * y / 2)


@pytest.mark.parametrize("a,b,c", [(3, 4, 5), (40, 9, 41)])
def test_high_precision_against_angular_boundary_identity(a, b, c):
    # d/d rho of the Cartesian Gaussian density equals the sum of mixed
    # coordinate derivatives. Two applications of the divergence theorem
    # leave surface integrals, with the dot product of the two normals.
    mp = mpmath.mp.clone()
    mp.dps = 60
    x, y = mp.one / 2, mp.mpf(5) / 4
    rho = mp.mpf(a) / c

    def integrand(q):
        b = 1 - q * q
        z = q * x * y / b
        angular = z * mp.hyp0f1(mp.mpf("2.5"), z * z / 4) / 3
        return (
            2
            * (x * y) ** 2
            / (mp.pi * b ** mp.mpf("1.5"))
            * mp.exp(-(x * x + y * y) / (2 * b))
            * angular
        )

    def maxwell(t):
        return mp.erf(t / mp.sqrt(2)) - mp.sqrt(2 / mp.pi) * t * mp.exp(-t * t / 2)

    ref = maxwell(x) * maxwell(y) + mp.quad(integrand, [0, rho])
    val = scalar_overlap(EYE, EYE, bra=([1, 0, 0], x), ket=([a, b, 0], c * y))
    assert abs(val / ref - 1) < mp.mpf("1e-50")


def test_permuted_ket_includes_the_cut():
    a = np.diag([2.0, 5.0, 0.1])
    b = np.diag([1.0, 0.75, 0.2])
    u = np.array([1.0, -0.6, 0.3])
    v = np.array([0.0, 0.0, 1.0])
    p = (2, 0, 3, 1)
    t = nn.permutations_and_weights(4)[0][solid.PERMS.index(p)]
    actual = scalar_overlap(a, b, bra=(u, 0.8), ket=(v, 1.1), permutation=p)
    expected = scalar_overlap(a, t.T @ b @ t, bra=(u, 0.8), ket=(t.T @ v, 1.1))
    reverse = scalar_overlap(b, a, bra=(v, 1.1), ket=(u, 0.8), permutation=tuple(np.argsort(p)))
    assert float(actual) == pytest.approx(float(expected), rel=5e-15, abs=0)
    assert abs(actual / reverse - 1) < 1e-50


def test_antisymmetrized_scalar_primitive():
    states = cluster_ladder.shapes(9)
    rows = [r for r in spinors.channel_rows(0, states, [1 / 36**2]) if not r[2]]

    def largest(key):
        return min((r for r in rows if r[1] == key), key=lambda r: np.linalg.det(r[0]))

    dd = largest(("dd", 0, 0))
    tri = largest(("three", 1, 0, 0))
    # The independent uncut spin graph and Jacobi rotations have binary64 inputs.
    t = nn.permutations_and_weights(4)[0]
    weights = solid.weights(0, (dd[1], tri[1]), reduce=False)[0, 1, :, 0]
    ref = weights @ np.linalg.det(dd[0] + t.transpose(0, 2, 1) @ tri[0] @ t) ** -1.5
    uncut = channel_overlap(dd, tri, None, None)
    assert float(uncut) == pytest.approx(ref, rel=2e-14)
    direct, exchange = channel_blocks(dd, tri, 26.0, 26.0)
    assert direct == 0
    assert 0 < float(exchange) < float(uncut)
    assert float(channel_overlap(tri, dd, 26.0, 26.0)) == pytest.approx(float(exchange), rel=1e-13)
    df, xf = channel_blocks(dd, dd, None, None)
    dc, xc = channel_blocks(dd, dd, 26.0, 26.0)
    assert float(dc / df) == pytest.approx(gammainc(1.5, (26 / 36) ** 2), rel=4e-14)
    assert abs(float(xc / xf) - 1) > 0.1
    assert float((dc + xc) * channel_overlap(tri, tri, 26.0, 26.0)) > float(exchange**2)
    with pytest.raises(ValueError, match="scalar"):
        channel_overlap(dd, tri, 26.0, 26.0, j=2)


def test_invalid_inputs():
    for cut in [([0, 0, 0], 1), ([1, 2], 1), ([0, 0, 1], -1), ([1, 0, 0], np.inf)]:
        with pytest.raises(ValueError):
            scalar_overlap(EYE, EYE, bra=cut)
    with pytest.raises(ValueError):
        scalar_overlap(-EYE, EYE)
    with pytest.raises(ValueError):
        scalar_overlap(EYE, EYE, permutation=(1, 1, 2, 3))
    with pytest.raises(ValueError):
        scalar_overlap(EYE, EYE, digits=6)
