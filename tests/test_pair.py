"""Independent analytic and grid checks for the bound pair solver."""

import math

import numpy as np
import pytest
from scipy.special import i1e

from cf import pair


def test_zero_energy_coulomb_exponential_tail():
    # The growing *regular* solution is known exactly. It samples a tail
    # spanning over 140 decades in amplitude. Compare logs, not residuals.
    r = np.array([0.002, 0.01, 0.1, 0.5, 1, 2, 4])
    c = pair._COULOMB / pair._KINETIC
    z = 2 * np.sqrt(c * r)
    reference = np.log(np.sqrt(r / c) * i1e(z)) + z
    result = pair._regular_log_solution(lambda x: pair._COULOMB / x, 0, r, 0.002)
    np.testing.assert_allclose(result, reference, atol=2e-6, rtol=0)


def test_exactly_solvable_confined_coulomb_ground_state():
    # Construct a Hooke atom with exact u = C r(1+b r)exp(-b²r²/2).
    # The artificial charge ensures substantial probability at the origin,
    # so this benchmark checks the absolute normalization and the cusp.
    c, quantum = pair._KINETIC, 0.1
    b = math.sqrt(quantum / (2 * c))
    charge = 2 * c * b

    def hooke(r):
        return charge / r + c * b**4 * r**2

    result = pair._states(hooke, 0.0, quantum, 1, 0.001, charge=charge)
    norm2 = (1 + 5 * math.sqrt(math.pi) / 8) / b**3
    assert result.energies_ev[0] == pytest.approx(5 * c * b**2, rel=1e-6)
    assert 10 ** result.log10_contact_a3[0] == pytest.approx(1 / (4 * math.pi * norm2), rel=1e-5)


def test_zero_core_radial_oscillator():
    c, q = pair._KINETIC, 0.06
    result = pair._states(lambda r: q**2 * r**2 / (4 * c), 0.0, q, 5, 0.002, charge=0)
    expected = q * (1.5 + 2 * np.arange(5))
    np.testing.assert_allclose(result.energies_ev, expected, rtol=1e-7)
    assert 10 ** result.log10_contact_a3[0] == pytest.approx((q / (2 * c * np.pi)) ** 1.5)


def test_contact_coefficient_and_crystal_modes():
    # Koonin & Nauenberg table 1 rounds A to 1.5e-16 cm³/s.
    assert pair.CONTACT_A3_S * 1e-24 == pytest.approx(1.5e-16, rel=0.03, abs=0)
    s = pair.solve(2.75, 40.0, 0.4)
    np.testing.assert_allclose(s.psi @ s.psi.T * s.dx_a, np.eye(12), atol=1e-9)
    assert np.all(np.diff(s.energies_ev) > 0)
    assert np.all(s.psi[:, 0] > 0)
    assert np.all(np.isfinite(s.log10_rates))
    assert np.all(np.diff(s.log10_rates) > 0)
    assert pair.thermal_log10_rate(s, 0) == s.log10_rates[0]
    assert s.log10_rates[0] < pair.thermal_log10_rate(s, 300) < s.log10_rates[-1]
    with pytest.raises(ValueError):
        pair.thermal_log10_rate(s, -1)


def test_screening_preserves_the_spring_at_the_minimum():
    d, q = 2.3, 0.07
    y = pair._trap(d, q, 0.4)
    delta = 1e-4
    vm, v0, vp = y(np.array([d - delta, d, d + delta]))
    assert v0 == 0
    assert (vm + vp) / delta**2 == pytest.approx(q**2 / (2 * pair._KINETIC), rel=1e-4)


def test_mesh_convergence_in_log_space_and_thermal_cutoff():
    coarse = pair.solve(2.75, 40.0, 0.4, levels=12, dx_a=0.004)
    fine = pair.solve(2.75, 40.0, 0.4, levels=24)
    np.testing.assert_allclose(coarse.log10_rates, fine.log10_rates[:12], atol=3e-5, rtol=0)
    assert pair.thermal_log10_rate(fine, 300) == pytest.approx(-102.82791, abs=0.0001)
    # Highly excited states can matter to contact even if populations look small.
    assert pair.thermal_log10_rate(fine, 600) - pair.thermal_log10_rate(coarse, 600) > 1.9


@pytest.mark.parametrize(
    "kwargs",
    [
        {"distance_a": -1},
        {"quantum_mev": 0},
        {"screening_a": np.nan},
        {"dx_a": np.inf},
        {"levels": -1},
        {"levels": 1.0},
        {"levels": True},
        {"levels": 256, "dx_a": 0.01},
    ],
)
def test_reject_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        pair.solve(**({"distance_a": 2, "quantum_mev": 100, "screening_a": 0.4} | kwargs))
