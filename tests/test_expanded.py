"""Independent contractions and finite-radius checks for the expanded channel basis."""

from pathlib import Path

import numpy as np
import pytest
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.linalg import block_diag
from scipy.special import gamma, gammaincc, spherical_jn

from cf import continuum, expanded, intrinsic, spinors
from cf import four_body as fb
from cf import tensor_radial as radial

ARCHIVE = Path(__file__).resolve().parents[1] / "results/resolved/intrinsic"


@pytest.mark.parametrize("j", [0, 2])
def test_contract_against_explicit_product_matrix(j):
    rng = np.random.default_rng(171 + j)
    clusters = tuple(
        intrinsic.load(ARCHIVE / f"compact_{name}.npz") for name in ("d_4", "t_2", "h_2")
    )
    # A general change of intrinsic coordinates exercises cancellation and both
    # distinct-pair orderings without rebuilding the Hamiltonian of a trimer.
    spectra = []
    for c in clusters:
        vec = np.column_stack((c.vector, rng.normal(size=(len(c.vector), 2))))
        spectra.append(continuum.Spectrum(np.array([c.energy, 2.0, 8.0]), vec, 0.0, 0.0))
    widths = np.array([0.25, 0.15, 0.08])
    rows = list(spinors.channel_rows(j, clusters, widths))
    columns = np.array([r[3] for r in rows])
    p, q = len(rows), (j + 2) * 2
    scale = rng.uniform(0.2, 1.8, size=p + q)
    raw = rng.standard_normal((3, p + q, p + q))
    full = raw + raw.transpose(0, 2, 1)
    lower = np.moveaxis(np.tril(full), 0, -1)
    n, h, meta = expanded.contract(
        j, clusters, spectra, widths, lower, scale, counts=(2, 1), radii=(2, 0)
    )
    m = (3 + j) * len(widths)
    assert len(meta) == 2 * (5 + 2 + j)
    transform = np.zeros((len(scale), m + len(meta) + q))
    transform[np.arange(p), columns] = [r[4] for r in rows]
    transform[p:, -q:] = np.eye(q)
    for col, item in enumerate(meta, m):
        channel = ("dd", "pt", "nh").index(item["partition"])
        v = spectra[channel].coeff
        right = v[:, item["right"]]
        if channel:
            group = channel + 2 * item["spin"]
            weight = 2 * right
        else:
            group = 0
            left = v[:, item["left"]]
            ordered = np.outer(left, right)
            both = (ordered + ordered.T) / np.sqrt(2 + 2 * (item["left"] == item["right"]))
            folded = np.triu(both) + np.tril(both, -1).T
            weight = np.sqrt(3) * folded[np.triu_indices(len(right))]
        idx = np.flatnonzero(columns == group * len(widths) + item["width_index"])
        transform[idx, col] = weight
    transform *= scale[:, None]
    for actual, primitive in zip((n, h), full[:2], strict=True):
        np.testing.assert_array_equal(actual, actual.T)
        np.testing.assert_allclose(
            actual, transform.T @ primitive @ transform, rtol=2e-13, atol=2e-12
        )
    # Omitting both kinds of internal functions must retain the ground blocks.
    n0, h0, empty = expanded.contract(
        j, clusters, spectra, widths, lower[:p, :p], scale[:p], counts=0, radii=(0,)
    )
    assert not empty
    np.testing.assert_allclose(n0, n[:m, :m], atol=1e-13)
    np.testing.assert_allclose(h0, h[:m, :m], atol=1e-13)
    with pytest.raises(ValueError):
        expanded.contract(j, clusters, spectra, widths, lower, scale[:-1])


@pytest.mark.parametrize("ch,ell", [(0, 0), (1, 2), (2, 2)])
def test_radial_interval_subtracts_exact_gaussian_tails(ch, ell):
    """Compare the correction with analytic tails and differentiated polynomials."""
    a = np.array([0.095, 0.009, 0.002])
    split, num = 13.7, 7
    n, k = expanded.radial_interval(a, ch, ell, split, num)
    kappa, charge = fb.KAPPA[ch], fb.CHARGE[ch]
    norm = np.sqrt(2 * a ** (ell + 1.5) / gamma(ell + 1.5))
    z = (a[:, None] + a) / 2

    def tail(power):
        t = (power + 1) / 2
        return np.outer(norm, norm) * gamma(t) * gammaincc(t, z * split**2) / (2 * z**t)

    missing = tail(2 * ell + 2)
    energy = kappa * (
        (ell + 1) * (2 * ell + 1) * tail(2 * ell)
        - 2 * z * (ell + 1) * missing
        + np.outer(a, a) * tail(2 * ell + 4)
    ) + charge * tail(2 * ell + 1)
    domain = (split, expanded.RADIUS)
    endpoints = norm * split ** (ell + 1) * np.exp(-a * split**2 / 2)
    leg = [Legendre.basis(i, domain=domain) for i in range(num + 1)]
    polys = [g * (leg[0] - leg[1]) / 2 for g in endpoints]
    polys.extend(leg[i] + leg[i + 1] for i in range(num))
    x, w = leggauss(64)
    r = split + (1 + x) * (expanded.RADIUS - split) / 2
    w *= (expanded.RADIUS - split) / 2
    u = np.array([p(r) for p in polys])
    du = np.array([p.deriv()(r) for p in polys])
    target_n = (u * w) @ u.T
    potential = charge / r + kappa * ell * (ell + 1) / r**2
    target_k = kappa * (du * w) @ du.T + (u * w * potential) @ u.T
    target_n[: len(a), : len(a)] -= missing
    target_k[: len(a), : len(a)] -= energy
    for result, expected in ((n, target_n), (k, target_k)):
        np.testing.assert_array_equal(result, result.T)
        np.testing.assert_allclose(result, expected, atol=5e-11, rtol=5e-12)


@pytest.mark.parametrize("j", [0, 2])
def test_neutral_free_solution_at_two_splits(j):
    """The surface derivative of the regular wave r j_ell(k r) fixes the impedance."""
    widths = np.geomspace(0.8, 30.0, 10) ** -2
    radius, probe = expanded.RADIUS, 40e-6
    kappa = fb.KAPPA[2]
    wave = 2.0 / radius
    release = kappa * wave**2 - probe
    energies = [-2.2, -8.0, -4.4 - release]
    norms, hams = [], []
    for ch in [0, 1, 2] if j == 0 else [0, 1, 2, 1, 2]:
        n, kin, coul = radial.direct(widths, ch, j if ch else 0)
        norms.append(n)
        threshold = energies[ch] if ch else 2 * energies[0]
        hams.append(fb.KAPPA[ch] * kin + fb.CHARGE[ch] * coul + threshold * n)
    args = j, block_diag(*norms), block_diag(*hams), widths, energies, []
    z = radius * wave
    expected = kappa * (1 / radius + wave * spherical_jn(j, z, True) / spherical_jn(j, z))
    for split in (20.0, 24.0):
        pencil = expanded.direct_match(*args, split=split, outer=16)
        np.testing.assert_allclose(pencil.release, [3.6, release], atol=1.0e-14)
        h, n, s = pencil.select(0, 0, 0)
        response = s @ np.linalg.solve(h - probe * n, s.T)
        np.testing.assert_allclose(response, np.diag(response.diagonal()), atol=1e-11)
        np.testing.assert_allclose(1 / response.diagonal()[2::2], expected, atol=5e-8, rtol=0)
    for split, outer in [(0, 8), (radius, 8), (20.0, 2)]:
        with pytest.raises(ValueError):
            expanded.direct_match(*args, split=split, outer=outer)
        with pytest.raises(ValueError):
            expanded.radial_interval(widths, 2, j, split, outer)
    with pytest.raises(ValueError):
        expanded.direct_match(*args[:4], [-2.2, -8.0, -3.0], [])
    with pytest.raises(ValueError):
        expanded.direct_match(j, args[1][:-1, :-1], args[2][:-1, :-1], *args[3:])


@pytest.mark.parametrize("j", [0, 2])
def test_select_independent_prefixes_preserves_surface_and_cross_terms(j):
    widths = np.array([0.03, 0.2])
    radii = (1, 0)
    meta = [dict(tier=i, width_index=k) for i in (1, 2) for k in radii]
    outer = 5
    nopen = (j + 3) * (outer + len(widths))
    base = nopen + len(meta)
    full = base + (j + 2) * 2
    rng = np.random.default_rng(7764 + j)
    raw = rng.normal(size=(full - (3 + j) * outer,) * 2)
    energies = [-2.2, -8.0, -7.0]
    norm, ham = raw @ raw.T, raw + raw.T
    p = expanded.direct_match(j, norm, ham, widths, energies, meta, outer=outer, radii=radii)
    h, n, s = p.select(2, 2, 2)
    assert h.shape == n.shape == (full, full) and s.shape == (3 + j, full)
    np.testing.assert_array_equal(s[:, (3 + j) * outer :], 0)
    np.testing.assert_array_equal(n[base:, base:], norm[-(full - base) :, -(full - base) :])
    np.testing.assert_array_equal(h, h.T)
    np.testing.assert_array_equal(n, n.T)
    for tier, count, kept in [(0, 1, []), (2, 0, []), (1, 2, [0, 1]), (2, 1, [0, 2])]:
        ix = [*range(nopen), *(nopen + i for i in kept), *range(base, base + 2 + j)]
        ht, nt, st = p.select(1, tier, count)
        np.testing.assert_array_equal(ht, h[np.ix_(ix, ix)])
        np.testing.assert_array_equal(nt, n[np.ix_(ix, ix)])
        np.testing.assert_array_equal(st, s[:, ix])
    for bad in ((-1, 1, 1), (3, 0, 0), (1, 3, 0), (1, 1, 3), (1, 0, -1)):
        with pytest.raises(ValueError):
            p.select(*bad)
