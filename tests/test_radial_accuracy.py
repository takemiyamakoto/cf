"""Independent Green functions for the localized open-channel probes."""

import mpmath
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import iv, kv, roots_legendre, spherical_jn, spherical_yn

from cf import four_body as fb
from cf import radial_accuracy as radial

RELEASE = (4.062368826261428, 3.3326476608827296)


def _green(ch, ell, radius, sigma):
    """Use tabulated special functions and their Wronskians, without derivatives."""
    kappa = fb.KAPPA[ch]
    b = fb.CHARGE[ch] / kappa
    if not ch:
        # W(sqrt(r) K1, sqrt(r) I1) = 1/2.
        def regular(r):
            return np.sqrt(r) * iv(1, 2 * np.sqrt(b * r))

        factor = 2 * np.sqrt(radius) * kv(1, 2 * np.sqrt(b * radius)) / kappa
    else:
        k = np.sqrt(RELEASE[ch - 1] / kappa)
        x = k * radius
        if ch == 1:
            mp = mpmath.mp.clone()
            mp.dps = 30
            eta = b / (2 * k)

            def regular(r):
                return float(mp.coulombf(ell, eta, k * r))

            outgoing = complex(mp.coulombg(ell, eta, x), regular(radius))
        else:

            def regular(r):
                return k * r * spherical_jn(ell, k * r)

            outgoing = -x * spherical_yn(ell, x) + 1j * regular(radius)
        factor = outgoing / (kappa * k)
    integral, _ = quad(
        lambda r: regular(r) * r ** (ell + 1) * np.exp(-0.5 * (r / sigma) ** 2), 0, radius
    )
    return factor * integral


def test_exact_responses_against_wronskians():
    rows = radial.scan(RELEASE, [26], sources=[5])
    assert {(r["channel"], r["ell"]) for r in rows} == {(0, 0), (1, 0), (2, 0), (1, 2), (2, 2)}
    for row in rows:
        ref = _green(row["channel"], row["ell"], 26, 5)
        result = complex(row["exact_real"], row["exact_imag"])
        value = complex(row["gaussian_real"], row["gaussian_imag"])
        assert result == pytest.approx(ref, rel=2e-12)
        assert abs(value / ref - 1) == pytest.approx(row["relative_amplitude_error"], abs=2e-12)
        assert abs(abs(value / ref) ** 2 - 1) == pytest.approx(
            row["relative_squared_error"], abs=4e-12
        )


def test_neutral_galerkin_against_sampled_wave_and_surface_load():
    radius = 40.0
    lengths = np.array([0.75, 2.0, 4.0, 8.0, 13.5, 27.0])
    rows = radial.scan(RELEASE, [radius], lengths, sources=[3])
    row = next(r for r in rows if r["channel"] == 2 and r["ell"] == 0)
    x, weights = roots_legendre(180)
    r = (x + 1)[:, None] * radius / 2
    weights *= radius / 2
    y = r * np.exp(-0.5 * (r / lengths) ** 2)
    dy = y * (1 / r - r / lengths**2)
    edge = radius * np.exp(-0.5 * (radius / lengths) ** 2)
    source = r[:, 0] * np.exp(-0.5 * (r[:, 0] / 3) ** 2)
    kappa, energy = fb.KAPPA[2], RELEASE[1]
    k = np.sqrt(energy / kappa)
    h = kappa * (dy.T * weights) @ dy - energy * (y.T * weights) @ y
    h = h - 1j * k * kappa * np.outer(edge, edge)
    response = edge @ np.linalg.solve(h, y.T @ (weights * source))
    surface = edge @ np.linalg.solve(h, edge)
    exact_surface = np.sin(k * radius) * np.exp(1j * k * radius) / (kappa * k)
    assert complex(row["gaussian_real"], row["gaussian_imag"]) == pytest.approx(response, rel=1e-10)
    assert row["scaled_surface_error"] == pytest.approx(
        kappa * k * abs(surface - exact_surface), rel=1e-10
    )


def test_long_interval_and_replacement_at_fixed_dimension():
    old = radial.scan(RELEASE, [45])
    assert max(r["relative_squared_error"] for r in old) == pytest.approx(0.1501399846)
    assert [len(radial.lengths_for(r)) for r in (33, 34, 40)] == [18, 19, 20]
    selected = radial.lengths_for(45, fixed_count=True)
    assert len(selected) == 18
    new = radial.scan(RELEASE, [45], lengths=selected, digits=30)
    assert max(r["relative_squared_error"] for r in new) < 0.001
    assert max(r["relative_amplitude_error"] for r in new) < 0.004
    assert new == radial.scan(RELEASE, [45], lengths=selected, digits=50)


@pytest.mark.parametrize(
    "options",
    [
        dict(lengths=[]),
        dict(lengths=[1, 1]),
        dict(sources=[0]),
        dict(radii=[np.nan]),
        dict(digits=5),
    ],
)
def test_invalid_scans(options):
    with pytest.raises(ValueError):
        radial.scan(RELEASE, **options)
