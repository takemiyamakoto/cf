"""Check the projected nuclear kernels and asymptotic flux with no native build."""

from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad_vec
from scipy.linalg import block_diag
from scipy.special import iv

from cf import four_body as fb

ARCHIVE = Path(__file__).resolve().parents[1] / "results/nuclear/scattering"


@pytest.fixture(scope="module")
def primary():
    return fb.load(ARCHIVE / "primary.npz")


def test_free_projected_channels():
    # Build independent whole-space direct kernels for normalized s Gaussians.
    # Subtracting and restoring the free motion must leave regular radial solutions.
    widths = np.geomspace(0.01, 1.0, 6)
    a, b = widths[:, None], widths[None, :]
    norm = (2 * np.sqrt(a * b) / (a + b)) ** 1.5
    kin = 3 * a * b / (a + b)
    coul = np.sqrt(2 * (a + b) / np.pi)
    limits = np.array([-4.0, -8.0, -7.0])
    blocks = [
        norm * (k * kin + q * coul + t) for k, q, t in zip(fb.KAPPA, fb.CHARGE, limits, strict=True)
    ]
    model = fb.Space(
        block_diag(norm, norm, norm), block_diag(*blocks), limits, widths, np.array([2.0, 8.0, 7.0])
    )
    s = fb.surface(model, num=32, radius=28)
    assert s.min_norm > 0 and s.rank == len(widths)
    derivative = s.derivative(0.0)
    z = 2 * np.sqrt(fb.CHARGE[0] * s.radius / fb.KAPPA[0])
    k = np.sqrt(s.release[1] / fb.KAPPA[2])
    assert derivative[0, 0] == pytest.approx(
        fb.KAPPA[0] * z * iv(0, z) / (2 * s.radius * iv(1, z)), rel=1e-9
    )
    assert derivative[2, 2] == pytest.approx(fb.KAPPA[2] * k / np.tan(k * s.radius), rel=1e-9)
    np.testing.assert_allclose(derivative, np.diag(derivative.diagonal()), atol=1e-10)


def _whittaker(radius, energy, channel):
    """Outgoing derivative and exp(2πη) times its imaginary part for ℓ=0."""
    k = np.sqrt(energy / fb.KAPPA[channel])
    eta = fb.CHARGE[channel] / (2 * k * fb.KAPPA[channel])
    y = 2 * k * radius

    # Rotate the Tricomi integral in W_{-iη,1/2}(-2ikr) to a decaying contour.
    # Its two moments give H+ and dH+/dr up to the same Coulomb normalization.
    def integrand(u):
        z = y + 1j * u
        return np.exp(-u + 1j * eta * np.log(1j * u / z)) * np.array([1, 1 / z])

    (j0, j1), _ = quad_vec(integrand, 0, np.inf, epsabs=1e-12, epsrel=1e-12)
    logder = 1j * k * (1 - 2 * eta * j1 / j0)
    # Wronskian k/|H+|², with the exponentially small Gamow factor removed.
    x = 2 * np.pi * eta
    scaled = k * x / (-np.expm1(-x) * abs(j0) ** 2)
    return logder.real + 1j * scaled * np.exp(-x), scaled


@pytest.mark.parametrize("radius", [12.0, 40.0, 48.0])
def test_outgoing(radius):
    energies = np.array([[1.3, 1.7], [4.0, 3.26], [8.0, 7.0]])
    batch = fb.outgoing(radius, energies)
    assert batch.shape == energies.shape
    for row, (ep, en) in zip(batch, energies, strict=True):
        expected = [_whittaker(radius, ep, 1)[0], 1j * np.sqrt(en / fb.KAPPA[2])]
        np.testing.assert_allclose(row, expected, rtol=0, atol=2e-11)
        np.testing.assert_allclose(fb.outgoing(radius, [ep, en]), expected, rtol=0, atol=2e-11)
    for bad in ([1.0], [0.0, 2.0], [3.0, -1.0], [np.inf, 1.0]):
        with pytest.raises(ValueError):
            fb.outgoing(radius, bad)


def test_react_and_current(primary):
    s = primary
    energies = np.array([[0.0, 1e-6], [0.001, 0.1]])
    derivative = s.derivative(energies)
    np.testing.assert_allclose(derivative, derivative.swapaxes(-1, -2), atol=1e-12)
    L, beta, amps = s.react(energies)
    assert L.shape == energies.shape
    assert amps.shape == beta.shape == energies.shape + (2,)
    assert (beta > 0).all()
    np.testing.assert_allclose(-L.imag, beta.sum(axis=-1), rtol=1e-11)
    for i in np.ndindex(energies.shape):
        l0, b0, a0 = s.react(float(energies[i]))
        np.testing.assert_allclose(l0, L[i], rtol=1e-10)
        np.testing.assert_allclose(b0, beta[i], rtol=1e-10)
        np.testing.assert_allclose(a0, amps[i], rtol=1e-10)
        # Apply the boundary matrix to the actual reduced radial wave.
        out = fb.outgoing(s.radius, s.release + energies[i])
        slope = derivative[i] @ np.r_[1.0, a0] / fb.KAPPA
        np.testing.assert_allclose(slope, np.r_[l0, out * a0], rtol=1e-10)
        current = (a0.conj() * slope[1:]).imag * fb.KAPPA[1:] / fb.KAPPA[0]
        np.testing.assert_allclose(current, b0, rtol=1e-10)


def _scatter(s, energy):
    """Solve all three open channels at once from the real pole expansion."""
    ep, en = s.release + energy
    ld, scaled = _whittaker(s.radius, energy, 0)
    lp, _ = _whittaker(s.radius, ep, 1)
    ln = 1j * np.sqrt(en / fb.KAPPA[2])
    out = fb.KAPPA * np.array([ld, lp, ln])
    r = (s.residues / (s.poles - energy)) @ s.residues.T
    green = np.linalg.solve(np.eye(3) - r @ np.diag(out), r)
    # With free boundary phases the collision matrix is symmetric and unitary.
    v = np.sqrt(out.imag)
    collision = np.eye(3) + 2j * np.outer(v, v) * green
    np.testing.assert_allclose(collision, collision.T, atol=1e-11)
    np.testing.assert_allclose(collision.conj().T @ collision, np.eye(3), atol=1e-11)
    # Scale the entrance flux before squaring the off-diagonal elements.
    # Eσ exp(2πη) includes 2/9 for identical unpolarized deuterons in 0+.
    prob = 4 * fb.KAPPA[0] * scaled * out.imag[1:] * abs(green[1:, 0]) ** 2
    return (2 * np.pi / 9) * fb.KAPPA[0] * 10 * prob


def test_threshold_from_positive_energies(primary):
    a, branches = fb.threshold(primary)
    assert a.real == pytest.approx(11.35149, rel=1e-4)
    assert a.imag == pytest.approx(-0.09332, rel=1e-4)
    np.testing.assert_allclose(branches, [6.70210, 5.08709], rtol=1e-4)
    # 100, 1 and 0.01 eV. The discrepancy from threshold should fall linearly.
    for mev in (1e-4, 1e-6, 1e-8):
        np.testing.assert_allclose(_scatter(primary, mev), branches, rtol=4 * mev)


@pytest.mark.parametrize("name,radius,rtol", [("r32", 32, 0.04), ("r48", 48, 2e-5)])
def test_matching_radius(primary, name, radius, rtol):
    other = fb.load(ARCHIVE / f"{name}.npz")
    assert primary.radius == 40 and other.radius == radius
    for s in (primary, other):
        assert s.min_norm > 0
        assert s.rank > 0
    a, branches = fb.threshold(primary)
    b, shifted = fb.threshold(other)
    np.testing.assert_allclose([b.real, b.imag], [a.real, a.imag], rtol=rtol)
    np.testing.assert_allclose(shifted, branches, rtol=rtol)
