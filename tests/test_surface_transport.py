"""Cross-check exterior transport against closed forms and independent solvers."""

from pathlib import Path

import mpmath
import numpy as np
import pytest

from cf import coupled, shifted
from cf import four_body as fb
from cf import surface_transport as st

ARCHIVE = Path(__file__).resolve().parents[1] / "results/integrals/expanded/scattering/primary.npz"


@pytest.fixture(scope="module", params=[0, 2])
def response(request):
    return coupled.load(ARCHIVE)[request.param // 2]


def test_charged_and_neutral_outgoing(response):
    # Independently use regular/irregular Coulomb functions, and their
    # derivative recurrence involving the next angular momentum.
    mp = st._context(30)
    ell = response.J
    channels = st._channels(mp, ell, response.release, 40e-6)
    r = mp.mpf("26.375")
    for ch in channels[1:]:
        k = mp.sqrt(ch[3])
        eta, rho = ch[2] / (2 * k), k * r

        def wave(n):
            return mp.coulombg(n, eta, rho) + mp.j * mp.coulombf(n, eta, rho)

        h = eta / (ell + 1)
        exact = k * ((ell + 1) / rho + h - mp.sqrt(1 + h**2) * wave(ell + 1) / wave(ell))
        got = st._outgoing(mp, ch, r)
        assert abs(got / exact - 1) < mp.mpf("1e-33")
        assert got.imag > 0


def test_zero_energy_coulomb_transfer():
    mp = st._context(35)
    channel = st._channels(mp, 0, [4.1, 3.3], 0)[0]
    _, kappa, b, _ = channel

    def basis(r):
        x = 2 * mp.sqrt(r * b)
        return mp.matrix(
            [
                [x * mp.besseli(1, x) / (2 * b), x * mp.besselk(1, x)],
                [kappa * mp.besseli(0, x), -2 * b * kappa * mp.besselk(0, x)],
            ]
        )

    a, c = 17, 53
    ref = basis(c) * mp.inverse(basis(a))
    t = st._transfer(mp, channel, a, c)
    assert mp.mnorm(t - ref, mp.inf) < mp.mpf("1e-39")
    assert abs(mp.det(t) - 1) < mp.mpf("1e-39")


def test_regular_solution_coulomb_and_centrifugal(response):
    # Check propagation of a solution independent of either outgoing slope.
    mp = st._context(32)
    ell = response.J
    channels = st._channels(mp, ell, response.release, 100e-6)
    for channel in channels:
        _, kappa, b, k2 = channel
        k = mp.sqrt(k2)
        eta = b / (2 * k)
        orbital = channel[0]

        def state(radius):
            def u(r):
                return mp.coulombf(orbital, eta, k * r)

            return mp.matrix([u(radius), kappa * mp.diff(u, mp.mpf(radius))])

        t = st._transfer(mp, channel, 48, 22)
        actual = t * state(48)
        expected = state(22)
        assert mp.norm(actual - expected) / mp.norm(expected) < mp.mpf("1e-34")


def test_archived_response_at_new_surface(response):
    previous = mpmath.mp.dps
    j = response.J
    q = response.release
    e = 40e-6
    d = st.derivative(response, e)
    slope, currents, amplitudes = st.react(j, q, e, 40, d)
    a, b, c = response.react(e)
    np.testing.assert_allclose(complex(slope), a, rtol=1e-10, atol=0)
    np.testing.assert_allclose(np.asarray(currents, float), b, rtol=1e-10, atol=0)
    np.testing.assert_allclose(np.asarray(amplitudes, complex), c, rtol=1e-10, atol=0)
    moved = st.transport(j, q, e, 40, 49, d)
    restored = st.transport(j, q, e, 49, 40, moved)
    assert max(abs(x - y) for x, y in zip(restored, d, strict=True)) < 1e-50
    _, unscaled, _ = st.react(j, q, e, 49, moved)
    assert max(abs(x / y - 1) for x, y in zip(unscaled, currents, strict=True)) > 0.01
    rows = st.check(response, e, radii=(32, 49), digits=35)
    assert [r["stop_fm"] for r in rows] == [32, 49]
    for row in rows:
        for field in (
            "entrance_change",
            "max_current_change",
            "loss_residual",
            "wronskian_error",
            "derivative_asymmetry",
        ):
            assert 0 <= row[field] < 1e-35
    assert mpmath.mp.dps == previous


def test_shifted_series_relocation_and_round_trip(response):
    # A mathematical inversion of the exterior transfer. No claim about
    # the physical validity of a point-Coulomb region inside the old join.
    moved = st.relocate(response, 22, digits=32)
    assert moved.radius == 22
    assert moved.J == response.J
    np.testing.assert_array_equal(moved.release, response.release)
    checks = st.relocation_check(response, moved, digits=32)
    assert [r["energy_ev"] for r in checks] == [0.0, 40.0, 100.0]
    assert max(r["max_current_change"] for r in checks) < 1e-12
    assert max(r["entrance_change"] for r in checks) < 1e-12
    restored = st.relocate(moved, digits=32)
    assert restored.radius == response.radius
    # Compare each term with its own scale, even at seventh order.
    for a, b in zip(restored.coefficients, response.coefficients, strict=True):
        assert np.linalg.norm(a - b) / np.linalg.norm(b) < 1e-8
    # The diagnostic must detect a change in the physical source.
    moved.coefficients[0, 0, 0] *= 1.001
    difference = st.relocation_check(response, moved, energies=(0.0,), digits=32)
    assert difference[0]["max_current_change"] > 1e-7


def test_reject_invalid_inputs():
    r = coupled.load(ARCHIVE)[0]
    d = np.eye(3)
    q = r.release
    with pytest.raises(ValueError):
        st.check(r, 2 * shifted.LIMIT)
    with pytest.raises(ValueError):
        st.check(r, 0, radii=(-4,))
    with pytest.raises(ValueError):
        st.relocate(r, 0)
    with pytest.raises(ValueError):
        st.transport(0, q, 0, 30, 40, d, digits=10)
    with pytest.raises(ValueError):
        st.transport(0, q, 0, 30, 40, d[:2, :2])
    with pytest.raises(ValueError):
        st.react(0, [1, 0], 0, 40, d)
    with pytest.raises(ValueError):
        st.react(0, q, -1, 40, d)
    a, b, _ = st.react(0, q, 0, 40, d)
    assert float(a) == 1 / fb.KAPPA[0] and all(x == 0 for x in b)
    d[0, 1] = 0.1
    with pytest.raises(ValueError):
        st.react(0, q, 0, 40, d)


def test_independent_surface_transfer_composition(response):
    # Treat this symmetric matrix as data at separate entrance and exit surfaces.
    direct = st.relocate(response, stop=44, product_start=32)
    mid = st.relocate(response, stop=41, product_start=32)
    via = st.relocate(mid, stop=44)
    for e in (0.0, 40e-6, 100e-6):
        np.testing.assert_allclose(direct.derivative(e), via.derivative(e), rtol=2e-11, atol=1e-13)
        np.testing.assert_allclose(direct.react(e)[1], via.react(e)[1], rtol=2e-11, atol=0)
    np.testing.assert_array_equal(
        st.relocate(response, product_start=response.radius).coefficients, response.coefficients
    )
