"""Validate the exterior transfer against closed-form and independently solved barriers."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc
from scipy.integrate import solve_ivp
from scipy.special import iv, kv

from cf import approach, exterior, inner, nonlinear, pair

RESULTS = Path(__file__).resolve().parents[1] / "results"
FM_A = sc.femto / sc.angstrom


def _basis(r):
    """Unit-Wronskian Coulomb basis, in fm, at zero energy."""
    b = pair._COULOMB * FM_A / pair._KINETIC
    z = 2 * np.sqrt(b * r)
    return np.sqrt(r / b) * iv(1, z), iv(0, z), z * kv(1, z), -2 * b * kv(0, z)


@pytest.mark.parametrize("radius", [5.0, 12.0, 40.0])
@pytest.mark.parametrize("end", [75.0, 1_000.0, 70_000.0])
def test_coulomb_columns_and_current(radius, end):
    def bare(r):
        assert np.all(r >= radius * FM_A)
        return pair._COULOMB / r

    p, q = exterior._columns(bare, 0, radius, end * FM_A, 0.003)
    f, df, g, dg = _basis(radius)
    F, _, G, _ = _basis(end)
    assert df * g - f * dg == pytest.approx(1, abs=1e-14)
    assert p == pytest.approx(np.log(-dg * F + df * G), abs=3e-7)
    assert q == pytest.approx(np.log(g * F - f * G), abs=3e-7)
    a = 8.1 - 0.7j
    L = (df - a * dg) / (f - a * g)
    amplitude = 0.25  # per square root Å
    transfer = (np.log(amplitude), p, q)
    flux = exterior.log10_flux(transfer, L, -L.imag)
    # SI current with the full analytic solution's Wronskian at the same amplitude.
    expected = (
        sc.hbar
        / pair._MU
        * (amplitude**2 / sc.angstrom)
        * (-a.imag * sc.femto / abs((F - a * G) * sc.femto) ** 2)
    )
    assert flux == pytest.approx(np.log10(expected), abs=4e-7)


def test_maximum_and_partial_currents():
    # Neither column need be representable without its logarithm.
    lu, p, q = transfer = (np.array([-1.0, 0.3]), np.array([857.0, 42.0]), np.array([860.0, 44.0]))
    b = np.exp(p - q)
    top = exterior.log10_bound(transfer)
    np.testing.assert_allclose(exterior.log10_flux(transfer, -1j * b, b), top, atol=1e-12)
    L = 0.3 - 1j * b
    total = exterior.log10_flux(transfer, L, b)
    assert np.all(total < top)
    parts = [exterior.log10_flux(transfer, L, x * b) for x in (0.3, 0.7)]
    np.testing.assert_allclose(np.logaddexp(*[p * np.log(10) for p in parts]) / np.log(10), total)
    assert np.isneginf(exterior.log10_flux(transfer, 1.0, 0.0)).all()
    # A negative real derivative can violate the nonresonant bound.
    assert np.all(exterior.log10_flux(transfer, -b - 0.1j * b, 0.1 * b) > top)
    for bad_l, loss in [(0.3j, 0), (-0.3j, 0.4), (0.1, -1), (np.nan, 0), (-1j, np.inf)]:
        with pytest.raises(ValueError):
            exterior.log10_flux(transfer, bad_l, loss)


def test_crystal_matching_and_radius_invariance():
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    record = inner.load_path(RESULTS / "inner", RESULTS / "nonlinear", task)
    surface = inner.Surface(record)
    spec = nonlinear.spectrum(surface, nonlinear.Mesh(levels=6))[0]
    # Neither origin density nor the contact-model rates may enter transport.
    invalid = np.full_like(spec.energies_ev, np.nan)
    spec = replace(spec, log10_contact_a3=invalid, log10_rates=invalid)
    start, end = 10.0, 35.0
    init = 0.1 - 0.003j
    at_start = exterior.transport(spec, surface, start)
    at_end = exterior.transport(spec, surface, end)
    logs = exterior.log10_flux(at_start, init, -init.imag)
    shifted = []
    for e in spec.energies_ev:

        def rhs(r, y):
            curvature = FM_A**2 * (surface(r * FM_A) - e) / pair._KINETIC
            return [y[1], curvature * y[0]]

        sol = solve_ivp(
            rhs, (start, end), [1.0 + 0j, init], method="DOP853", rtol=1e-11, atol=1e-13
        )
        assert sol.success
        shifted.append(sol.y[1, -1] / sol.y[0, -1])
    L = np.asarray(shifted)
    np.testing.assert_allclose(exterior.log10_flux(at_end, L, -L.imag), logs, rtol=0, atol=1e-5)
    for radius in (0, -1, np.nan, np.inf, 1e7):
        with pytest.raises(ValueError):
            exterior.transport(spec, surface, radius)
