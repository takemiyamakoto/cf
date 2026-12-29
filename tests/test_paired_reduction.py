"""Compare two-word elimination with independent high-precision full inverses."""

import os
import shutil
from types import SimpleNamespace

import mpmath
import numpy as np
import pytest

from cf import paired_basis, paired_reduction, shifted

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="two-word residuals require a C++17 compiler",
)


def _mp_pair(mp, pair):
    a, b = pair
    return mp.matrix(a.tolist()) + mp.matrix(b.tolist())


def _close(mp, actual, ref, relative):
    magnitude = mp.mnorm(ref, mp.inf)
    assert magnitude > 0
    assert mp.mnorm(_mp_pair(mp, actual) - ref, mp.inf) < magnitude * mp.mpf(relative)


def _inverse_form(a, m):
    # Invert the entire matrix, then invert the open block of the inverse.
    return ((a**-1)[:m, :m]) ** -1


@pytest.mark.parametrize("positive", [True, False])
def test_stationary_form_and_refined_columns(positive):
    mp = mpmath.mp.clone()
    mp.dps = 65
    m = 3
    rng = np.random.default_rng(421)
    q, _ = np.linalg.qr(rng.normal(size=(6, 6)))
    spectrum = np.array([2e-6, 0.04, 0.7, 1.2, 2.3, 3.1])
    if not positive:
        spectrum[2] *= -1
    d = (q * spectrum) @ q.T
    v = (q * np.sqrt(abs(spectrum))) @ rng.normal(size=(6, m)) * 0.1
    a = np.block([[2 * np.eye(m), v.T], [v, (d + d.T) / 2]])
    b = rng.uniform(-0.2, 0.2, size=a.shape)
    low = (b + b.T) * np.spacing(a)
    ref = _mp_pair(mp, (a, low))
    form, y, _, diag = paired_reduction.schur((a, low), m, positive, 2)
    assert 1 <= diag["iterations"] <= 4 and diag["last_relative_correction"] < 2e-10
    _close(mp, form, _inverse_form(ref, m), "2e-22")
    # The lower entries of A Y vanish. Its top block is the Schur form.
    product = ref * _mp_pair(mp, y)
    assert mp.mnorm(product[m:, :], mp.inf) < mp.mpf("3e-16")
    assert mp.mnorm(product[:m, :] - _mp_pair(mp, form), mp.inf) < mp.mpf("3e-15")
    if not positive:
        with pytest.raises(ArithmeticError, match="pivot"):
            paired_reduction.schur((a, low), m, True, 1)


@pytest.mark.parametrize("j,closed", [(0, 1), (2, 2)])
def test_energy_series_from_full_inverse_moments(j, closed, monkeypatch):
    """Obtain all Taylor coefficients via the full resolvent, with no interior solve."""
    mp = mpmath.mp.clone()
    mp.dps = 70
    monkeypatch.setattr(paired_basis, "widths", lambda: np.array([0.3]))
    monkeypatch.setattr(paired_basis, "NINNER", 2)
    m = 3 + j
    per_width = 2
    first = m + 2 * per_width
    dim = first + 2 * (j + 2)
    # Keep one of two compact blocks and only the requested closed widths.
    ids = np.r_[:m, first : first + (j + 2), m : m + closed * per_width]
    np.testing.assert_array_equal(paired_reduction.subset(j, dim, closed, 1, 2), ids)
    rng = np.random.default_rng(514 + j)
    z = rng.normal(size=(dim, dim))
    n = np.eye(dim) + 0.025 * (z @ z.T)
    y = rng.normal(size=(dim, dim))
    diagonal = np.linspace(0.008, 0.025, dim)
    diagonal[first] = -0.015
    states = [SimpleNamespace(energy=v) for v in (-2.2245, -8.515, -7.787)]
    low = [(np.array([value]), np.empty((0, 0))) for value in (2.0**-54, 2.0**-55, -(2.0**-56))]
    h = 2 * states[0].energy * n + np.diag(diagonal) + 0.00025 * (y + y.T)
    matrix = np.stack([n, h, n * (2.0**-55), -h * (2.0**-56)], axis=-1)
    item = paired_reduction.eliminate(
        j, (None, states, None), low, matrix, closed, 1, jobs=2, stored=2
    )
    assert item.dimension == len(ids)
    assert len(item.coefficients) == 8
    np.testing.assert_array_equal(item.energy_low, [r[0][0] for r in low])
    selected = matrix[np.ix_(ids, ids)]
    norm = _mp_pair(mp, (selected[:, :, 0], selected[:, :, 2]))
    ham = _mp_pair(mp, (selected[:, :, 1], selected[:, :, 3]))
    threshold = 2 * (mp.mpf(states[0].energy) + mp.mpf(float(low[0][0][0])))
    ham -= threshold * norm
    _close(mp, item.forms[0], _inverse_form(norm, m), "1e-25")
    _close(mp, item.forms[1], _inverse_form(ham + 35 * norm, m), "1e-25")
    center = ham - mp.mpf(shifted.ENERGY) * norm
    slope = mp.mpf(shifted.STEP) * norm
    inv = center**-1
    # If B(z)=(A-zD)^-1, then B_i=A^-1 D B_{i-1}.
    # Invert the series of its open block by coefficient convolution.
    cols = inv[:, :m]
    open_terms = [cols[:m, :]]
    expected = [open_terms[0] ** -1]
    for k in range(1, 8):
        cols = inv * slope * cols
        open_terms.append(cols[:m, :])
        rhs = mp.zeros(m)
        for p in range(1, k + 1):
            rhs += open_terms[p] * expected[k - p]
        expected.append(-expected[0] * rhs)
    for actual, ref in zip(item.coefficients, expected, strict=True):
        _close(mp, actual, ref, "1e-23")
    for e in (0.0, shifted.LIMIT):
        t = (mp.mpf(e) - mp.mpf(shifted.ENERGY)) / mp.mpf(shifted.STEP)
        polynomial = mp.zeros(m)
        for pair in reversed(item.coefficients):
            polynomial = t * polynomial + _mp_pair(mp, pair)
        endpoint = _inverse_form(ham - mp.mpf(e) * norm, m)
        assert mp.mnorm(polynomial - endpoint, mp.inf) < mp.mpf("1e-18")
