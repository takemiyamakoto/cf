"""Analytic spinor products against earlier kernels and separated clusters."""

import os
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.special import gamma
from threadpoolctl import threadpool_limits

from cf import coupled_basis as cb
from cf import coupled_nn, intrinsic, solid, spinors, tensor_dd
from cf import four_body as fb
from cf import tensor_basis as tb

ARCHIVE = Path(__file__).resolve().parents[1] / "results/resolved/intrinsic"
native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="a C++17 compiler is required for the spinor kernels",
)


@pytest.fixture(scope="module")
def clusters():
    return tuple(intrinsic.load(ARCHIVE / f"compact_{name}.npz") for name in ("d_4", "t_2", "h_2"))


@pytest.fixture(scope="module")
def fit():
    with threadpool_limits(limits=1):
        return coupled_nn.calibrate()


def _normalized(rows, J, fit, reduce):
    scale, arr = spinors.elements(rows, J, fit, 2, reduce=reduce)
    a = np.moveaxis(arr, -1, 0) * np.outer(scale, scale)
    n = np.arange(len(rows))
    a[:, n, n] /= 2
    return a + a.transpose(0, 2, 1)


@native
@pytest.mark.parametrize("J", [0, 2])
def test_compact_blocks(J, fit):
    """Check every compact S and D block with the independent single-harmonic formulas."""
    rng = np.random.default_rng(128 + J)
    rows = []
    sectors = [(J, 0), (2, 2)] if not J else [(2, 0), (0, 2), (1, 2), (2, 2)]
    blocks = []
    for spin, ell in sectors:
        m = 6
        a = rng.normal(size=(m, 3, 3))
        a = a @ a.transpose(0, 2, 1) + 0.4 * np.eye(3)
        axis = rng.normal(size=(m, 3))
        labels = np.arange(m) % len(tb.states(spin))
        b = tb.Basis(a, labels, axis, None, spin)
        bounds = slice(len(rows), len(rows) + m)
        rows.extend(
            (x, ("c", spin, ell, int(idx)), [u] if ell else [])
            for x, u, idx in zip(a, axis, labels, strict=True)
        )
        blocks.append((ell, b, bounds))
    with threadpool_limits(limits=1):
        actual = _normalized(rows, J, fit, False)
        overlap, hamiltonian, four = np.zeros_like(actual)
        for i, (ell, b, k) in enumerate(blocks):
            n, h, t, v = cb.central(b, ell, 2, central_cutoff=fit.central_cutoff)
            overlap[k, k] = n
            hamiltonian[k, k] = h + fit.central * t + intrinsic.THREE_BODY * v
            four[k, k] = cb.hyperradial(b, ell, [2.0], 2)[0]
            if not ell:
                continue
            for other, d, dest in blocks[: i + 1]:
                matrix = (
                    tensor_dd.matrix(b, d, [fit.cutoff], 2, J=J)
                    if other
                    else cb.sd(b, d, [fit.cutoff], 2)
                )
                hamiltonian[k, dest] += fit.strength * matrix[0]
                if dest != k:
                    hamiltonian[dest, k] = hamiltonian[k, dest].T
        for computed, expected in zip(actual, (overlap, hamiltonian, four), strict=True):
            np.testing.assert_allclose(computed, expected, atol=3.0e-12, rtol=2.0e-11)


@pytest.mark.parametrize("J", [0, 2])
def test_magnetic_norms_and_permutations(J, clusters):
    rows = [*spinors.channel_rows(J, clusters, [0.24]), *spinors.compact_rows(J, 4, 0)]
    for key in {r[1] for r in rows}:
        spin, iso = solid.wave(J, key)
        np.testing.assert_allclose(np.linalg.norm(spin), 1, atol=2.0e-14, rtol=0.0)
        np.testing.assert_allclose(np.linalg.norm(iso), 1, atol=2.0e-14, rtol=0.0)
    for kind in ("dd", "three", "c"):
        for other in ("dd", "three", "c"):
            weights = solid.representatives(kind, other)
            assert weights.sum() == 24 and (weights >= 0).all()


@native
@pytest.mark.parametrize("J", [0, 2])
def test_full_exchange_and_reduced_cosets(J, fit, clusters):
    """Include products of two internal Ds and internal D times relative D."""
    rows = [*spinors.channel_rows(J, clusters, [0.31]), *spinors.compact_rows(J, 3, 0)]
    assert any(len(axes) == 2 for _, _, axes, *_ in rows)
    rng = np.random.default_rng(223 + J)
    rows = [rows[i] for i in rng.permutation(len(rows))]
    with threadpool_limits(limits=1):
        full = _normalized(rows, J, fit, False)
        reduced = _normalized(rows, J, fit, True)
        reverse = _normalized(rows[::-1], J, fit, True)
    np.testing.assert_allclose(reduced, full, rtol=3.0e-10, atol=8.0e-12)
    np.testing.assert_allclose(reverse[:, ::-1, ::-1], full, rtol=3.0e-10, atol=8.0e-12)


@native
@pytest.mark.parametrize("J", [0, 2])
def test_separated_thresholds(J, fit, clusters):
    """Broad relative Gaussians isolate each intrinsic state with little exchange."""
    d, t, h = clusters
    channel = np.array([0, 1, 2] if not J else [0, 1, 2, 1, 2])
    ell = (channel != 0) * J
    energy = np.array([2 * d.energy, t.energy, h.energy])[channel]
    errors = []
    for b in (512.0, 1024.0):
        w = b**-2
        expected = energy + fb.KAPPA[channel] * w * (ell + 1.5)
        expected += fb.CHARGE[channel] * np.sqrt(w) * gamma(ell + 1) / gamma(ell + 1.5)
        with threadpool_limits(limits=1):
            n, h0, v = spinors.matrices(J, clusters, [w], 0, fit, 2)
        errors.append(np.array([n - np.eye(len(channel)), h0 - np.diag(expected), v]))
    np.testing.assert_allclose(errors[-1][0], 0, atol=1e-6)
    np.testing.assert_allclose(errors[-1][1], 0, atol=2e-5)
    np.testing.assert_allclose(errors[-1][2], 0, atol=1e-7)
    # Short-range contributions for the Gaussian S wave scale as b^(-3).
    # Remove that leading finite-width effect to check the limiting energies.
    np.testing.assert_allclose((8 * errors[1] - errors[0]) / 7, 0, atol=1.0e-7)


@native
@pytest.mark.parametrize("J", [0, 2])
def test_separated_product_probabilities(J, fit, clusters):
    # A unit total norm could hide compensating errors between S and D components.
    # Split every relative channel by the number of intrinsic D harmonics.
    d, t, h = clusters
    rows = list(spinors.channel_rows(J, clusters, [1024.0**-2]))
    with threadpool_limits(limits=1):
        metric = _normalized(rows, J, fit, True)[0]
    p = d.d_probability
    weights = [(1 - p) ** 2, 2 * p * (1 - p), p**2]
    for cluster in [t, h] if not J else [t, h, t, h]:
        weights.extend([1 - cluster.d_probability, cluster.d_probability])
    x = np.zeros((len(rows), len(weights)))
    for i, (_, key, _, col, coeff) in enumerate(rows):
        if col == 0:
            idx = (key[1] + key[2]) // 2
        else:
            idx = 2 * col + 1 + key[2] // 2
        x[i, idx] = coeff
    np.testing.assert_allclose(x.T @ metric @ x, np.diag(weights), atol=1.0e-6, rtol=0)
