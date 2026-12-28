"""Independent radial quadrature, normalization, and resolution checks."""

import math

import numpy as np
import pytest
from scipy.integrate import quad

from cf import lindhard, pair


def _direct_reduction(r, ell, kf):
    """Unsubtracted radial integral using independent adaptive quadrature."""
    cusp = 2 * kf

    def fraction(q):
        x = q / cusp
        if x == 0:
            response = 1.0
        elif x == 1:
            response = 0.5
        elif x > 50:
            z = x**-2
            response = z * (1 / 3 + z * (1 / 15 + z / 35))
        else:
            response = 0.5 + (1 - x * x) / (2 * x) * math.atanh(min(x, 1 / x))
        return response / (q * q * ell * ell + response)

    inner = quad(
        lambda q: fraction(q) * (math.sin(r * q) / (r * q) if r * q else 1),
        0,
        cusp,
        epsrel=1.0e-11,
        epsabs=1.0e-11,
    )[0]
    if r:
        tail = quad(
            lambda q: fraction(q) / (r * q),
            cusp,
            np.inf,
            weight="sin",
            wvar=r,
            epsabs=1.0e-11,
            limlst=300,
        )[0]
    else:
        tail = quad(fraction, cusp, np.inf, epsabs=1.0e-11, epsrel=1.0e-11)[0]
    return (inner + tail) * pair._COULOMB * 2 / math.pi


def test_lindhard_normalization_and_large_wave_number():
    z = np.array([0.0, 1.0e-8, 0.5, 1.0, 2.0, 1.0e6])
    actual = lindhard._shape(z)
    expected = np.array(
        [1.0, 1.0, 0.5 + 0.375 * math.log(3), 0.5, 0.5 - 0.375 * math.log(3), 1 / 3e12]
    )
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=0.0)


@pytest.mark.parametrize("ell,kf", [(0.4, 2.7), (0.2, 1.3), (0.8, 2.14)])
def test_contact_and_real_space_against_quadrature(ell, kf):
    d = 2.5
    shift = lindhard.contact_shift_ev(ell, kf)
    assert 0 < shift < pair._COULOMB / ell
    assert shift == pytest.approx(_direct_reduction(0.0, ell, kf), abs=1e-8)
    spline = lindhard._reduction(d, ell, kf)
    for r in (0.047, 0.33, 1.1, 2.15, d):
        assert spline(r) == pytest.approx(_direct_reduction(r, ell, kf), abs=3.0e-8)
    assert spline(0) == pytest.approx(shift, abs=1.0e-8)
    assert spline(0, 1) == pytest.approx(0, abs=1.0e-10)


def test_coulomb_pole_and_site_curvature():
    d, quantum = 2.86, 0.037
    potential = lindhard._trap(d, quantum, 0.4, 2.7)
    delta = 1.0e-5
    at_origin, left, at_site, right = potential(np.array([1.0e-10, d - delta, d, d + delta]))
    assert 1.0e-10 * at_origin == pytest.approx(pair._COULOMB, abs=1.0e-8)
    assert at_site == 0
    assert (left + right) / delta**2 == pytest.approx(quantum**2 / (2 * pair._KINETIC), rel=2.0e-4)


def test_contact_resolution():
    d, quantum, ell, kf = 2.86, 37.0, 0.4, 2.7
    s = lindhard.solve(d, quantum, ell, kf, 12)
    fine = lindhard.solve(d, quantum, ell, kf, 12, dx_a=0.0015)
    tighter = lindhard._trap(d, quantum / 1000, ell, kf, dy=0.0175, cutoff=40, order=30)
    ref = pair._states(tighter, d, quantum / 1000, 12, 0.003)
    for improved in (fine, ref):
        np.testing.assert_allclose(s.log10_rates, improved.log10_rates, atol=1.0e-5, rtol=0.0)
    np.testing.assert_allclose(s.psi @ s.psi.T * s.dx_a, np.eye(12), atol=1e-9)


def test_unstable_site_is_reported():
    with pytest.raises(ArithmeticError, match="lower minimum"):
        lindhard.solve(2.86, 37.0, 0.15, 2.71)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"distance_a": float("inf")},
        {"kf_inv_a": 0},
        {"screening_a": -1.0},
        {"quantum_mev": math.nan},
        {"levels": True},
        {"dx_a": 1.0},
        {"levels": 256, "dx_a": 0.01, "quantum_mev": 100.0},
    ],
)
def test_input_validation(kwargs):
    with pytest.raises(ValueError):
        lindhard.solve(
            **(
                {"distance_a": 2.5, "quantum_mev": 37.0, "screening_a": 0.4, "kf_inv_a": 2.7}
                | kwargs
            )
        )
