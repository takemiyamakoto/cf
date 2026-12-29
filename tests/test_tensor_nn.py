"""Independent radial-grid checks of the deuteron tensor matching."""

import numpy as np
import pytest
from scipy.linalg import eigh_tridiagonal, solve_banded

from cf.tensor_nn import calibrate


def _box_response(coupling, step):
    """Solve directly for reduced u and w in a 70 fm box with zero endpoints."""
    r = np.arange(step, 70, step)
    kinetic = 41.47
    diagonal = 2 * kinetic / step**2 - 67.599 * np.exp(-((1.29624 * r / 2) ** 2))
    off = np.full(len(r) - 1, -kinetic / step**2)
    energy, states = eigh_tridiagonal(diagonal, off, select="i", select_range=(0, 0))
    u = states[:, 0] * np.sign(states[0, 0]) / np.sqrt(step)
    k = np.sqrt(-energy[0] / kinetic)
    d_channel = diagonal + 6 * kinetic / r**2 - energy[0]
    matrix = np.array([np.r_[0, off], d_channel, np.r_[off, 0]])
    v = coupling.strength * r**2 * np.exp(-((coupling.cutoff * r / 2) ** 2))
    source = np.sqrt(8) * v * u
    w = solve_banded((1, 1), matrix, -source)
    # Recover both asymptotic amplitudes at two radii outside the potential.
    tail = np.rint(np.array([14, 20]) / step).astype(int) - 1
    x = k * r[tail]
    a_s = u[tail] * np.exp(x)
    eta = w[tail] / u[tail] / (1 + 3 / x + 3 / x**2)
    return np.array([-energy[0], *a_s, *eta, step * (w @ w), step * (source @ w)])


@pytest.mark.parametrize("cutoff", [1.29624, 1.11479])
def test_recover_mixing_and_energy_shift(cutoff):
    fit = calibrate(cutoff)
    coarse = _box_response(fit, 0.02)
    fine = _box_response(fit, 0.01)
    # Cancel the centered finite difference's leading O(step²) error.
    limit = (4 * fine - coarse) / 3
    expected = [
        fit.binding_mev,
        fit.asymptotic_s,
        fit.asymptotic_s,
        0.0256,
        0.0256,
        fit.d_norm,
        fit.second_order_mev,
    ]
    np.testing.assert_allclose(limit, expected, rtol=3e-7, atol=0)


def test_first_order_scaling_and_iteration_warning():
    fit = calibrate()
    assert fit.strength == pytest.approx(-13.01101, abs=1e-5)
    assert fit.second_order_mev < -fit.binding_mev
    half = calibrate(eta=fit.eta / 2)
    assert half.strength == pytest.approx(fit.strength / 2)
    assert half.d_norm == pytest.approx(fit.d_norm / 4)
    assert half.second_order_mev == pytest.approx(fit.second_order_mev / 4)
    assert half.binding_mev == pytest.approx(fit.binding_mev, rel=1e-10)


@pytest.mark.parametrize("cutoff,eta", [(0, 0.0256), (-1, 0.0256), (np.inf, 0.0256), (1, np.nan)])
def test_invalid_calibration(cutoff, eta):
    with pytest.raises(ValueError):
        calibrate(cutoff, eta)
