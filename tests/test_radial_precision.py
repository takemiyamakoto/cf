"""Independent quadrature and surface checks for the analytic matching correction."""

import mpmath
import numpy as np
import pytest
from scipy.linalg import block_diag
from scipy.special import spherical_jn

from cf import expanded
from cf import four_body as fb
from cf import radial_precision as rp
from cf import tensor_radial as radial


@pytest.fixture(scope="module")
def quadrature():
    ctx = mpmath.mp.clone()
    ctx.dps = 55
    leg = ctx.gauss_quadrature(32, "legendre")
    lag = ctx.gauss_quadrature(32, "laguerre")
    return ctx, list(zip(*leg, strict=True)), list(zip(*lag, strict=True))


def _reference(quadrature, widths, ch, ell, split, num):
    """Integrate the outer basis directly and the removed tails by Gauss–Laguerre."""
    mp, leg, lag = quadrature
    kappa, charge = mp.mpf(float(fb.KAPPA[ch])), mp.mpf(float(fb.CHARGE[ch]))
    a = list(map(mp.mpf, widths))
    s = mp.mpf(split)
    d = expanded.RADIUS - s
    c = [mp.sqrt(2 * v ** (ell + 1.5) / mp.gamma(ell + 1.5)) for v in a]
    left = [v * s ** (ell + 1) * mp.exp(-u * s**2 / 2) for v, u in zip(c, a, strict=True)]
    n, h = mp.zeros(len(a) + num), mp.zeros(len(a) + num)
    for x, w in leg:
        r = s + (1 + x) * d / 2
        p = [mp.legendre(i, x) for i in range(num + 1)]
        dp = [0] + [i * (p[i - 1] - x * p[i]) / (1 - x**2) for i in range(1, num + 1)]
        b = [v * (1 - x) / 2 for v in left] + [p[i] + p[i + 1] for i in range(num)]
        db = [-v / 2 for v in left] + [dp[i] + dp[i + 1] for i in range(num)]
        y = mp.matrix(b)
        dy = mp.matrix(db) * (2 / d)
        mass = (y * y.T) * (w * d / 2)
        n += mass
        h += (dy * dy.T) * (kappa * w * d / 2) + mass * (
            charge / r + kappa * ell * (ell + 1) / r**2
        )
    for i, v in enumerate(a):
        for j, u in enumerate(a):
            z = (v + u) / 2
            # t=z(r²-s²) factors the small exponential out of the integral.
            for t, w in lag:
                r = mp.sqrt(s**2 + t / z)
                m = w * mp.exp(-z * s**2) * c[i] * c[j] * r ** (2 * ell + 1) / (2 * z)
                slopes = ((ell + 1) / r - v * r) * ((ell + 1) / r - u * r)
                n[i, j] -= m
                h[i, j] -= m * (kappa * (slopes + ell * (ell + 1) / r**2) + charge / r)
    return np.array(n.tolist(), float), np.array(h.tolist(), float)


@pytest.mark.parametrize("ch,ell", [(0, 0), (1, 2), (2, 2)])
def test_tiny_corrections_agree_with_independent_quadrature(quadrature, ch, ell):
    args = [0.06, 0.25], ch, ell, 24.0, 6
    n, h = rp.radial_interval(*args)
    assert 0 < n[1, 1] < 1e-50
    for actual, expected in zip((n, h), _reference(quadrature, *args), strict=True):
        np.testing.assert_array_equal(actual, actual.T)
        np.testing.assert_allclose(actual[:2, :2], expected[:2, :2], atol=0, rtol=2e-15)
        np.testing.assert_allclose(actual, expected, rtol=2e-15, atol=1e-45)


def test_guard_digits_for_thin_interval_and_cache_isolation():
    # A growing P_n component in Q_n would overwhelm this calculation with
    # fixed working precision. The neutral derivative form is known exactly.
    split = expanded.RADIUS - 0.25
    args = np.array([0.08, 0.01]), 2, 0, split, 32
    prior = mpmath.mp.dps
    n, h = rp.radial_interval(*args)
    assert mpmath.mp.dps == prior
    assert np.isfinite(n).all()
    assert h[-1, -1] == pytest.approx(fb.KAPPA[2] * 4 * 32**2 / 0.25, rel=1e-15)
    assert n[-1, -1] == pytest.approx(0.25 * (1 / 65 + 1 / 63), rel=1e-15)
    n.fill(np.nan)
    h.fill(np.nan)
    nn, hh = rp.radial_interval(*args)
    assert np.isfinite(nn).all() and np.isfinite(hh).all()
    # Turn on the Coulomb and centrifugal forms, including the repeated pole.
    _, d = rp.radial_interval(args[0], 1, 2, split, 32)
    extra = (d[-1, -1] - hh[-1, -1]) / nn[-1, -1]

    def potential(r):
        return fb.CHARGE[1] / r + 6 * fb.KAPPA[1] / r**2

    assert potential(expanded.RADIUS) < extra < potential(split)


@pytest.mark.parametrize("j", [0, 2])
def test_neutral_surface_impedance(monkeypatch, j):
    monkeypatch.setattr(expanded, "radial_interval", rp.radial_interval)
    widths = np.geomspace(0.8, 30, 10) ** -2
    wave = 2.0 / expanded.RADIUS
    probe = 40e-6
    energies = [-2.2, -8.0, -4.4 - fb.KAPPA[2] * wave**2 + probe]
    n, h = [], []
    for ch in [0, 1, 2] if j == 0 else [0, 1, 2, 1, 2]:
        norm, kin, coul = radial.direct(widths, ch, j if ch else 0)
        threshold = energies[ch] if ch else 2 * energies[0]
        n.append(norm)
        h.append(fb.KAPPA[ch] * kin + fb.CHARGE[ch] * coul + threshold * norm)
    pencil = expanded.direct_match(
        j, block_diag(*n), block_diag(*h), widths, energies, [], outer=16, split=20.0
    )
    s = pencil.s[2]
    impedance = 1 / (s @ np.linalg.solve(pencil.h - probe * pencil.n, s))
    expected = fb.KAPPA[2] * (
        1 / expanded.RADIUS + wave * spherical_jn(j, 2, True) / spherical_jn(j, 2)
    )
    assert impedance == pytest.approx(expected, abs=2e-8)


def test_bad_interval():
    for split, num in [(40.0, 8), (0.0, 8), (24.0, 2), (24.0, 3.1)]:
        with pytest.raises(ValueError):
            rp.radial_interval([0.4], 0, 0, split, num)
    with pytest.raises(ValueError):
        rp.radial_interval([0.0], 1, 2, 24.0, 8)
