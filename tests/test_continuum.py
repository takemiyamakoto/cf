"""Closed-channel ordering, exchange symmetry and separated pseudostate limits."""

import os
import shutil
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.special import gamma
from threadpoolctl import threadpool_limits

from cf import continuum, coupled_nn, intrinsic, spinors
from cf import four_body as fb

ARCHIVE = Path(__file__).resolve().parents[1] / "results/resolved/intrinsic"
native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="C++17 needed for cluster integrals"
)


@pytest.fixture(scope="module")
def sample():
    # Arbitrary orthonormal states. Dense rotations exercise off-diagonal products.
    rng = np.random.default_rng(213)

    def state(n, energy):
        values = np.r_[energy, np.arange(1.0, n)]
        return continuum.Spectrum(values, np.linalg.qr(rng.normal(size=(n, n)))[0], 0.0, 0.0)

    return state(4, -2.22), state(6, -8.48), state(6, -7.72)


@pytest.mark.parametrize("J", [0, 2])
def test_nested_contraction(J, sample):
    widths = [1.5, 0.2, 0.08]
    x, columns = continuum.contraction(J, sample, widths, 3, indices=[0, 2])
    assert x.shape == ((10 + (2 + J) * 6) * 3, (9 + (2 + J) * 3) * 2)
    assert len(columns) == x.shape[1]
    assert all(c["threshold_mev"] > 0.001 for c in columns)
    for n in range(4):
        y, prefix = continuum.contraction(J, sample, widths, n, indices=[0, 2])
        assert prefix == columns[: len(prefix)]
        assert (y != x[:, : len(prefix)]).nnz == 0
    z, trimer_only = continuum.contraction(J, sample, widths, (0, 2), indices=[2])
    ix = [
        i
        for i, c in enumerate(columns)
        if c["partition"] != "dd" and c["tier"] <= 2 and c["width_index"] == 2
    ]
    assert trimer_only == [columns[i] for i in ix]
    assert (z != x[:, ix]).nnz == 0
    # One ground and all nine excited products span Sym^2(R^4).
    w, _ = continuum.contraction(J, sample, widths, (3, 0), indices=[0])
    g = sample[0].coeff[:, 0]
    i, j = np.triu_indices(4)
    incident = g[i] * g[j] * np.where(i == j, 1, 2)
    assert np.linalg.matrix_rank(np.column_stack((incident, w[:10].toarray()))) == 10
    assert w[10:].nnz == 0


def test_unordered_deuteron_normalization(sample):
    d = sample[0]
    x, meta = continuum.contraction(0, sample, [0.5], (3, 0))
    for column, row in enumerate(meta):
        left, right = row["left"], row["right"]
        ordered = np.outer(d.coeff[:, left], d.coeff[:, right])
        sym = (ordered + ordered.T) / np.sqrt(2 + 2 * (left == right))
        assert np.linalg.norm(sym) == pytest.approx(1.0)
        # sqrt(3) times the normalized symmetric wave, folded into i<=j.
        folded = np.triu(sym) + np.tril(sym, -1).T
        expected = np.sqrt(3) * folded[np.triu_indices(4)]
        np.testing.assert_allclose(x[:10, column].toarray().ravel(), expected)


def test_invalid_channels(sample):
    for counts in (-1, (4, 0), (0, 6), (1, 4, 3), 1.1):
        with pytest.raises(ValueError):
            continuum.contraction(0, sample, [1.0], counts)
    for ix in ([], [1], [0, 0], [-1], [0.5]):
        with pytest.raises(ValueError):
            continuum.contraction(2, sample, [1.0], 1, indices=ix)
    t = replace(sample[1], energies=np.array([-8.48, -4.44]))
    with pytest.raises(ArithmeticError, match="open"):
        continuum.contraction(0, (sample[0], t, sample[2]), [1.0], 1)


@pytest.fixture(scope="module")
def compact():
    clusters = tuple(
        intrinsic.load(ARCHIVE / f"compact_{state}.npz") for state in ("d_4", "t_2", "h_2")
    )
    with threadpool_limits(limits=1):
        fit = coupled_nn.calibrate()
        levels = continuum.spectra(fit, clusters)
    return fit, clusters, levels


@native
def test_orthogonal_pseudostates(compact):
    fit, clusters, levels = compact
    for bound, states in zip(clusters, levels, strict=True):
        assert len(states.energies) == bound.rank
        assert states.energies[0] == bound.energy
        np.testing.assert_array_equal(states.coeff[:, 0], bound.vector)
        assert np.all(np.diff(states.energies) > 0)
        assert states.norm_error < 1e-10 and states.residual_mev < 1e-8
    d, t, h = clusters
    with pytest.raises(ValueError, match="ground state"):
        continuum.spectra(fit, (replace(d, energy=d.energy - 1), t, h))
    with pytest.raises(ValueError, match="trimer"):
        continuum.spectra(fit, (d, h, t))


@native
@pytest.mark.parametrize("J", [0, 2])
def test_separated_closed_channels(J, compact):
    # Recompute antisymmetrized norms, energies and all off-diagonal couplings.
    fit, clusters, levels = compact
    w = 2048.0**-2
    rows = list(spinors.channel_rows(J, clusters, [w]))
    x, cols = continuum.contraction(J, levels, [w], 2)
    s, lower = spinors.elements(rows, J, fit, 1)
    y = x.toarray() * s[:, None]
    ch = np.array([("dd", "pt", "nh").index(c["partition"]) for c in cols])
    ell = np.array([c["ell"] for c in cols])
    energies = np.array([c["threshold_mev"] for c in cols]) + 2 * clusters[0].energy
    energies += fb.KAPPA[ch] * (ell + 1.5) * w
    energies += fb.CHARGE[ch] * np.sqrt(w) * gamma(ell + 1) / gamma(ell + 1.5)
    expected = np.eye(len(cols)), np.diag(energies), np.zeros((len(cols), len(cols)))
    for a, ref, tol in zip(np.moveaxis(lower, -1, 0), expected, (2e-7, 2e-6, 1e-8), strict=True):
        mat = a + a.T - np.diag(a.diagonal())
        np.testing.assert_allclose(y.T @ mat @ y, ref, rtol=0, atol=tol)
