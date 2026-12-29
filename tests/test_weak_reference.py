"""Reference tests for finite-interior weak gradient integrals."""

import mpmath
import numpy as np
import pytest

from cf import pionless as nn
from cf import restricted_overlap, solid
from cf.weak_reference import quadratic_forms, scalar_forms


def test_uncut_and_empty():
    a = np.array([[1, 0.3, 0], [0.3, 2, 0.3], [0, 0.3, 0.75]])
    b = np.diag([0.2, 1.2, 1])
    n, k = scalar_forms(a, b)
    assert float(n) == pytest.approx(np.linalg.det(a + b) ** -1.5, rel=2e-15)
    assert float(k / n) == pytest.approx(3 * np.trace(a @ np.linalg.inv(a + b) @ b), rel=2e-15)
    assert scalar_forms(a, b, ket=([1, 0, 0], 0)) == (0, 0)
    with pytest.raises(ValueError):
        scalar_forms(a, b, bra=([0, 0, 0], 1))


def test_parallel_cuts_against_explicit_s_wave_integrals():
    mp = mpmath.mp.clone()
    mp.dps = 60
    a = [1, 2, mp.mpf("0.3")]
    b = [2, 3, mp.mpf("0.5")]
    s = mp.mpf("1.4")
    n, k = scalar_forms(mp.diag(a), mp.diag(b), ([0, 0, 1], s), ([0, 0, -3], 4 * s))
    assert (n, k) == scalar_forms(mp.diag(a), mp.diag(b), ([0, 0, 1], s))
    # Separate two unrestricted Jacobi vectors from the spherical radial integral.
    volume = mp.fprod((a[i] + b[i]) ** mp.mpf("-1.5") for i in range(2))
    internal = 3 * mp.fsum(mp.mpf(a[i]) * b[i] / (a[i] + b[i]) for i in range(2))

    def g(r):
        return volume * mp.sqrt(2 / mp.pi) * mp.exp(-(a[2] + b[2]) * r**2 / 2)

    norm = mp.quad(lambda r: g(r) * r**2, [0, s])
    grad = mp.quad(lambda r: g(r) * r**4 * a[2] * b[2], [0, s])
    reduced = mp.quad(lambda r: g(r) * (1 - a[2] * r**2) * (1 - b[2] * r**2), [0, s])
    assert abs(n - norm) < 1e-50
    assert abs(k - internal * n - grad) < 1e-50
    assert abs(grad + s * g(s) - reduced) < 1e-50


@pytest.mark.parametrize("ell", [0, 2])
def test_reduced_radial_surface_term(ell):
    # The three-dimensional angular gradient contributes ell*(ell+1)
    # to both forms. Only the radial derivative contributes on the sphere.
    mp = mpmath.mp.clone()
    mp.dps = 55
    s = mp.mpf("1.3")
    a, b = mp.mpf("0.3"), mp.mpf("0.8")

    def spatial(r):
        return r ** (2 * ell) * mp.exp(-(a + b) * r**2 / 2)

    def form(k):
        return mp.quad(
            lambda r: spatial(r) * ((k - a * r**2) * (k - b * r**2) + ell * (ell + 1)),
            [0, s],
        )

    assert abs(form(ell + 1) - form(ell) - s * spatial(s)) < 1e-48
    if ell == 2:
        # A pair of identical H₂ axes contracts to r⁴/15. The other
        # two Jacobi vectors give a volume factor of 1/8 and gradient
        # expectation 3. Neither factor depends on the cut.
        u = [0, 0, 1]
        n, k = quadratic_forms(mp.diag([1, 1, a]), mp.diag([1, 1, b]), u, u, (u, s), (u, s))
        scale = mp.sqrt(2 / mp.pi) / 120
        expected = scale * mp.quad(lambda r: r**2 * spatial(r), [0, s])
        assert abs(n / expected - 1) < 1e-31
        assert abs(k / (3 * expected + scale * form(2)) - 1) < 1e-31


def test_permuted_three_plus_one_against_derivative_of_restricted_overlap():
    mp = mpmath.mp.clone()
    mp.dps = 85
    a = mp.diag([2, mp.mpf("0.5"), mp.mpf("0.1")])
    b = mp.diag([1, mp.mpf("0.75"), mp.mpf("0.2")])
    p = (2, 0, 3, 1)
    v = mp.matrix([0, 0, 2 / mp.sqrt(3)])
    t = mp.matrix(nn.permutations_and_weights(4)[0][solid.PERMS.index(p)].tolist())
    # Bring the ket and the surface on which it ends into the same frame.
    b = t.T * b * t
    bra = (v, mp.mpf("2.4"))
    ket = (t.T * v, mp.mpf("3.2"))
    n, k = scalar_forms(a, b, bra, ket)
    nn_rev, k_rev = scalar_forms(b, a, ket, bra)
    assert abs(nn_rev / n - 1) < 1e-48
    assert abs(k_rev / k - 1) < 1e-48

    # At fixed cut axes, differentiating the exponential in direction
    # -(AB+BA) inserts the gradient product X^t AB X.
    def f(h):
        return restricted_overlap.scalar_overlap(
            a - h * (a * b + b * a), b, bra=bra, ket=ket, digits=75
        )

    h = mp.mpf("1e-23")
    assert abs(n / f(0) - 1) < 1e-48
    assert abs((f(h) - f(-h)) / (2 * h * k) - 1) < 1e-42


@pytest.mark.parametrize("v", [[0, -1, 0], [-3, 4, 0], [4, 3, 0]])
def test_two_ball_symmetry_and_signed_correlation(v):
    mp = mpmath.mp.clone()
    mp.dps = 58
    a = mp.eye(3) / 2
    bra, ket = ([1, 0, 0], 1), (v, mp.norm(v))
    n, k = scalar_forms(a, a, bra, ket, digits=35)

    # Changing a common isotropic precision is equivalent to rescaling
    # both radii. Verify the gradient with a direct radial scale difference.
    def f(t):
        return restricted_overlap.scalar_overlap(a * (1 + t), a, bra=bra, ket=ket, digits=53)

    h = mp.mpf("1e-14")
    assert abs(n / f(0) - 1) < 1e-32
    assert abs((f(h) - f(-h)) / (2 * h * k) + 1) < 1e-24
