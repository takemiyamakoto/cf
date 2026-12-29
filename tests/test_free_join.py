"""Independent regular solutions and finite-interval Gaussian calculations."""

import mpmath
import numpy as np
import pytest
from scipy.linalg import qr, solve_triangular
from scipy.special import gamma, iv, roots_legendre, spherical_jn

from cf import four_body as fb
from cf import free_join
from cf.spinor_study import radial_widths

RELEASE = (4.0663, 3.3379)


@pytest.fixture(scope="module")
def scan():
    return free_join.scan(RELEASE, radii=[26])


def test_uncoupled_regular_channels(scan):
    mp = mpmath.mp.clone()
    mp.dps = 40
    assert len(scan) == 20
    for row in scan:
        if row["opened"] != 15:
            continue
        ch, ell = row["channel"], row["ell"]
        s = row["split_fm"]
        kappa, charge = fb.KAPPA[ch], fb.CHARGE[ch]
        if ch == 0:
            b = charge / kappa
            x = 2 * np.sqrt(b * s)
            ref = x * iv(1, x) / (2 * b * kappa * iv(0, x))
        elif ch == 1:
            k = mp.sqrt(mp.mpf(RELEASE[0]) / float(kappa))
            eta = float(charge) / (2 * k * float(kappa))

            def wave(r):
                return mp.coulombf(ell, eta, k * r)

            ref = float(wave(s) / (float(kappa) * mp.diff(wave, mp.mpf(s))))
        else:
            x = s * np.sqrt(RELEASE[1] / kappa)
            u = spherical_jn(ell, x)
            ref = s * u / (kappa * (u + x * spherical_jn(ell, x, derivative=True)))
        assert row["regular_g"] == pytest.approx(ref, rel=2e-13, abs=1e-14)


def test_finite_gram_and_free_response_against_quadrature(scan):
    # Orthogonalize sampled Gaussians first to avoid squaring their condition number.
    x, weights = roots_legendre(200)
    s = 26.0
    r = ((x + 1) * s / 2)[:, None]
    root = np.sqrt(weights * s / 2)[:, None]
    for row in scan:
        ch, ell, n = row["channel"], row["ell"], row["opened"]
        w = np.r_[radial_widths(), 1 / np.array(free_join.EXTRA) ** 2][:n]
        a = ell + 1
        c = np.sqrt(2 * w ** (a + 0.5) / gamma(a + 0.5))
        y = c * r**a * np.exp(-w * r**2 / 2) * root
        dy = y * (a / r - w * r)
        edge = c * s**a * np.exp(-w * s**2 / 2)
        q, tri = qr(y, mode="economic")
        du = solve_triangular(tri.T, dy.T, lower=True).T
        boundary = solve_triangular(tri.T, edge, lower=True)
        inv = solve_triangular(tri, np.eye(n))
        cond = np.linalg.norm(y.T @ y, np.inf) * np.linalg.norm(inv @ inv.T, np.inf)
        kappa = fb.KAPPA[ch]
        potential = kappa * ell * (ell + 1) / r**2 + fb.CHARGE[ch] / r
        h = q.T @ ((potential - row["relative_energy_mev"]) * q) + kappa * du.T @ du
        g = boundary @ np.linalg.solve(h, boundary)
        assert row["norm_rcond_inf"] == pytest.approx(1 / cond, rel=1e-7, abs=0)
        assert row["gaussian_g"] == pytest.approx(g, rel=1e-7, abs=0)
    assert max(r["relative_error"] for r in scan if r["opened"] == 15) > 0.06
    assert max(r["relative_error"] for r in scan if r["opened"] == 18) < 1e-5


def test_guard_digits_and_nonzero_energy():
    a, b = (
        free_join.scan(RELEASE, radii=[22], energy_ev=100, digits=digits) for digits in (30, 60)
    )
    assert a == b
    assert min(r["norm_rcond_inf"] for r in a) < 1e-17


@pytest.mark.parametrize(
    "kwargs", [dict(digits=10), dict(radii=[0]), dict(extra=[12]), dict(energy_ev=200)]
)
def test_invalid_scan(kwargs):
    with pytest.raises(ValueError):
        free_join.scan(RELEASE, **kwargs)
