"""Independent spin, sphere and correlated Gaussian quadratures for D-to-D transfer."""

import math
import os
import shutil
from itertools import permutations, product

import numpy as np
import pytest
from scipy.special import roots_hermitenorm, roots_legendre

from cf import pionless as nn
from cf import tensor_basis as tb
from cf import tensor_dd as dd

native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="a C++17 compiler is required to regenerate kernels",
)


def _coupled(spin, J, z, plus):
    # Direct J=M wavefunctions. Multiplying Y_lm by √(4π) makes the
    # integration measure dΩ/(4π) for all the angular checks.
    y = {
        0: np.sqrt(5) / 2 * (3 * z**2 - 1),
        1: -np.sqrt(15 / 2) * z * plus,
        2: np.sqrt(15 / 8) * plus**2,
    }
    y[-1], y[-2] = -y[1].conj(), y[2].conj()
    s0 = np.array([s for s, _ in tb.states(spin)])
    if spin == 0:
        return y[2][:, None, None] * s0
    if spin == 1:
        s1 = np.array([np.kron(nn._doublet(i % 2), [1, 0]) for i in range(len(s0))])
        return (np.sqrt(2) * y[2][:, None, None] * s0 - y[1][:, None, None] * s1) / np.sqrt(3)

    # Generate the symmetric spin states by successive total-spin lowering.
    lower = np.zeros((16, 16))
    for i in range(16):
        for bit in (1, 2, 4, 8):
            if not i & bit:
                lower[i + bit, i] = 1
    state = {2: np.eye(16)[0]}
    for m in (2, 1, 0, -1):
        state[m - 1] = lower @ state[m] / np.sqrt(6 - m * (m - 1))
    if J == 0:
        wave = sum((-1) ** m * y[-m][:, None] * s for m, s in state.items()) / np.sqrt(5)
    else:
        wave = (
            2 * y[2][:, None] * state[0]
            - np.sqrt(6) * y[1][:, None] * state[1]
            + 2 * y[0][:, None] * state[2]
        ) / np.sqrt(14)
    return wave[:, None, :]


@pytest.mark.parametrize("sb,sk,J", [*[(s, t, 2) for s in range(3) for t in range(3)], (2, 2, 0)])
def test_angular_sphere(sb, sk, J):
    # The production angular contraction fixes the pair direction and sums M.
    # Here we hold M fixed and integrate the full directional dependence.
    z, w = roots_legendre(6)
    z, w = np.repeat(z, 12), np.repeat(w / 24, 12)
    plus = np.sqrt(1 - z**2) * np.exp(1j * np.arange(len(z)) * np.pi / 6)
    a, b = _coupled(sb, J, z, plus), _coupled(sk, J, z, plus)
    ta = np.array([t for _, t in tb.states(sb)])
    tb_iso = np.array([t for _, t in tb.states(sk)])
    idx = np.arange(16).reshape((2,) * 4)
    index = idx.ravel()
    sign_z = [1 - 2 * ((index >> (3 - i)) & 1) for i in range(4)]

    def along(s, i):
        flip = index ^ (8 >> i)
        off = np.where(sign_z[i] == 1, plus[:, None].conj(), plus[:, None])
        return z[:, None, None] * sign_z[i] * s + off[:, None, :] * s[:, :, flip]

    weights = dd.weights(sb, sk, J)
    perms = list(permutations(range(4)))
    for p in (0, 3, 13):
        order = idx.transpose(perms[p]).ravel()
        sign = np.linalg.det(np.eye(4)[list(perms[p])])
        s, t = b[:, :, order], tb_iso[:, order]
        for k, (i, j) in enumerate(tb.PAIRS):
            zz = sign_z[i] * sign_z[j]
            flip = index ^ (8 >> i) ^ (8 >> j)
            dot = zz * s + (1 - zz) * s[:, :, flip]
            tensor = 3 * along(along(s, i), j) - dot
            angle = np.einsum("qbi,qki,q->bk", a.conj(), tensor, w)
            proj = ta @ (t - t[:, idx.swapaxes(i, j).ravel()]).T / 2
            np.testing.assert_allclose(
                weights[:, :, p, k], angle * proj * sign / 24, atol=2e-15, rtol=0
            )


def _sample(spin, count=6):
    rng = np.random.default_rng(43 + spin)
    a = rng.normal(size=(count, 3, 3))
    a = a @ a.transpose(0, 2, 1) + 0.45 * np.eye(3)
    labels = np.arange(count) % len(tb.states(spin))
    return tb.Basis(a, labels, rng.normal(size=(count, 3)), None, spin)


def _primitive(bra, i, ket, j, cutoff, J):
    # Integrate directly under each regulated covariance by Gauss-Hermite
    # quadrature. Use Q(x)=3x_z²−|x|² as a component of all three tensors.
    a, u = bra.a[i], bra.axis[i]
    b, v = ket.a[j], ket.axis[j]
    rot, _ = nn.permutations_and_weights(4)
    edge = tb.DIFF[:, :, None] * tb.DIFF[:, None, :]
    c = np.linalg.inv(a + (rot.transpose(0, 2, 1) @ b @ rot)[:, None] + cutoff**2 / 2 * edge)
    points, w = roots_hermitenorm(4)
    grid = np.array(list(product(points, repeat=3)))
    w3 = np.prod(np.array(list(product(w, repeat=3))), axis=1) / (2 * np.pi) ** 1.5
    xyz = np.linalg.cholesky(c) @ grid.T

    def centered(val):
        return val**2 - (val**2 @ w3)[..., None]

    y = centered(u @ xyz)
    z = centered(np.einsum("pi,pkig->pkg", v @ rot, xyz))
    r = centered(np.einsum("ki,pkig->pkg", tb.DIFF, xyz))
    # Cartesian directions are independent after centering. Three factors
    # on the same axis give the multiplier 2³ + (-1)³ + (-1)³.
    t, wt = roots_legendre(6)
    moment = 6 * ((y * z * r) @ w3) / (wt @ (3 * t**2 - 1) ** 3 / 2)
    ang = dd.weights(bra.spin, ket.spin, J)[bra.labels[i], ket.labels[j]]
    norm = (64 * np.linalg.det(a) * np.linalg.det(b)) ** 0.75 * np.linalg.det(c) ** 1.5
    va, vb = u @ np.linalg.solve(a, u) / 2, v @ np.linalg.solve(b, v) / 2
    return np.sum(norm * ang * moment) / (15 * va * vb)


@native
@pytest.mark.parametrize("sb,sk,J", [(0, 2, 2), (1, 1, 2), (2, 1, 2), (2, 2, 2), (2, 2, 0)])
def test_gaussian_moments_and_reciprocity(sb, sk, J):
    bra = _sample(sb)
    ket = bra if sb == sk else _sample(sk, 5)
    before = [x.copy() for x in (bra.a, bra.axis, bra.scale, ket.scale)]
    cutoffs = [0.0, 1.29624, 1.6]
    v = dd.matrix(bra, ket, cutoffs, 2, J=J)
    # Distinct object forces the full rectangular implementation.
    duplicate = tb.Basis(ket.a, ket.labels, ket.axis, None, ket.spin)
    rev = dd.matrix(duplicate, bra, cutoffs[:2], 1, J=J)
    assert v.shape == (3, len(bra.a), len(ket.a))
    np.testing.assert_allclose(v[:2], rev.swapaxes(1, 2), atol=1e-14, rtol=1e-12)
    np.testing.assert_allclose(v[1:2], dd.matrix(bra, ket, cutoffs[1:2], 1, J=J), atol=1e-14)
    for old, new in zip(before, (bra.a, bra.axis, bra.scale, ket.scale), strict=True):
        np.testing.assert_array_equal(old, new)
    for i, j in ((1, 1), (3, 2), (5, 4)):
        for k, cutoff in enumerate(cutoffs):
            expected = _primitive(bra, i, ket, j, cutoff, J)
            assert v[k, i, j] == pytest.approx(expected, abs=1e-13, rel=1e-12)
    assert np.max(abs(v)) > 1e-5


def test_forbidden_blocks_and_invalid_inputs():
    zero, one = _sample(0), _sample(1)
    for a, b in [(zero, zero), (zero, one), (one, zero)]:
        np.testing.assert_array_equal(dd.matrix(a, b, [1.3], 1), np.zeros((1, 6, 6)))
    for cutoff in ([], [-1.0], [math.nan], [[1.0]]):
        with pytest.raises(ValueError):
            dd.matrix(one, one, cutoff, 1)
    with pytest.raises(ValueError):
        dd.matrix(zero, one, [1.0], 1, J=0)
    with pytest.raises(ValueError):
        dd.matrix(zero, one, [1.0], 0)


@native
def test_quintet_ratio_and_axis_normalization():
    a = _sample(2)
    scale = np.array([-1, 0.25, 5, 2.0, -0.7, -1.3])
    b = tb.Basis(a.a, a.labels, a.axis * scale[:, None], None, 2)
    v0 = dd.matrix(b, b, [1.29624], 2, J=0)
    v2 = dd.matrix(a, a, [1.29624], 2, J=2)
    np.testing.assert_allclose(v0, -(14 / 3) * v2, atol=1e-14, rtol=1e-12)
