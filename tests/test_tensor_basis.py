"""Independent angular, Cartesian Gaussian, and few-nucleon checks."""

import math
import os
import shutil
from itertools import combinations

import numpy as np
import pytest
from scipy.special import roots_legendre

from cf import pionless as nn
from cf import tensor_basis as tb

native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="a C++17 compiler is required to regenerate kernels",
)


@pytest.mark.parametrize("spin", [0, 1])
def test_full_angular_projection(spin):
    # Independently integrate Y* S12 Y00 on the sphere, summing BOTH m_L
    # contributions for spin one. Sigma.n |up> = z |up> + (x+iy) |down>.
    z, w = roots_legendre(9)
    phi = np.arange(12) * np.pi / 6
    plus = np.sqrt(1 - z[:, None] ** 2) * np.exp(1j * phi)
    y22 = np.sqrt(15 / 8) * plus**2
    y21 = -np.sqrt(15 / 2) * z[:, None] * plus
    weights = tb.tensor_weights(spin)
    idx = np.arange(16).reshape((2,) * 4)
    p = tb.INCOMING[0][1]
    for k, (s0, iso) in enumerate(tb.states(spin)):
        s1 = np.kron(nn._doublet(k % 2), [1.0, 0.0])
        for m, (i, j) in enumerate(tb.PAIRS):
            a, b = 8 >> i, 8 >> j
            v = 3 * s0[a + b] * plus**2 * y22.conj()
            if spin:
                v = (
                    np.sqrt(2 / 3) * v
                    - np.sqrt(3) * (s1[a] + s1[b]) * z[:, None] * plus * y21.conj()
                )
            integral = w @ v.mean(axis=1) / 2
            proj = iso @ (p - p[idx.swapaxes(i, j).ravel()]) / 2
            assert weights[k, 0, m] == pytest.approx(np.sqrt(15) * integral * proj / 24, abs=2e-15)


def _sample(spin):
    rng = np.random.default_rng(204 + spin)
    a = rng.normal(size=(6, 3, 3))
    a = a @ a.transpose(0, 2, 1) + 0.3 * np.eye(3)
    return tb.Basis(a, np.arange(6) % len(tb.states(spin)), rng.normal(size=(6, 3)), None, spin)


def _reference(d, i, j):
    # Use explicit 3x3 determinant updates, the heat kernel for kinetic energy
    # and a quadrature over Gaussian exponents for 1/r.
    a, b = d.a[i], d.a[j]
    left, right = d.axis[i], d.axis[j]
    rotations, weights = nn.state_weights(4, tb.states(d.spin))
    w = weights[d.labels[i], d.labels[j]]
    right = right @ rotations
    b = rotations.transpose(0, 2, 1) @ b @ rotations
    scale = d.scale[i] * d.scale[j]

    def overlap(matrix, axis=right):
        c = np.linalg.inv(a + matrix)
        return scale * np.linalg.det(c) ** 1.5 * np.einsum("i,pij,pj->p", left, c, axis) ** 2

    def heat(t):
        u = np.linalg.inv(np.eye(3) + 2 * t * b)
        return np.linalg.det(u) ** 1.5 * overlap(b @ u, np.einsum("pij,pj->pi", u, right))

    h = 1.0e-5
    deriv = (heat(-2 * h) - 8 * heat(-h) + 8 * heat(h) - heat(2 * h)) / (12 * h)
    kinetic, coul, vs, vt, v3, ls, lt, l3 = nn.INTERACTION
    n = overlap(b) @ w[:, 0]
    e = -kinetic * deriv @ w[:, 0]
    edges = [np.outer(x, x) for x in tb.DIFF]
    x, wt = roots_legendre(72)
    for k, edge in enumerate(edges):
        e += vs * overlap(b + ls * edge) @ w[:, 1 + k]
        e += vt * overlap(b + lt * edge) @ w[:, 7 + k]
        invr = sum(
            z * 2 / (1 - t) ** 2 * overlap(b + 2 * ((1 + t) / (1 - t)) ** 2 * edge)
            for t, z in zip(x, wt, strict=True)
        )
        e += 2 * coul / np.sqrt(np.pi) * invr @ w[:, 13 + k]
    for k, ijk in enumerate(combinations(range(4), 3)):
        subset = [edges[tb.PAIRS.index(pair)] for pair in combinations(ijk, 2)]
        for one, two in combinations(subset, 2):
            e += v3 * overlap(b + l3 * (one + two)) @ w[:, 19 + k]
    return n, e


@native
@pytest.mark.parametrize("spin", [0, 1])
def test_native_central(spin):
    d = _sample(spin)
    n, h = tb.central(d, jobs=2)
    for i, j in [(0, 0), (3, 1), (5, 4), (2, 5)]:
        overlap, energy = _reference(d, i, j)
        assert n[i, j] == pytest.approx(overlap, abs=1.0e-14)
        assert h[i, j] == pytest.approx(energy, abs=1.0e-8)
    assert np.min(np.linalg.eigvalsh(n)) > 0


@native
@pytest.mark.parametrize("spin", [0, 1])
def test_native_tensor(spin):
    s, d = _sample(2), _sample(spin)
    cutoffs = [1.29624, 1.6]
    v = tb.insertion(d, s, cutoffs, 2)
    w = tb.tensor_weights(spin)
    for i, j in [(1, 1), (2, 0), (5, 3)]:
        for idx, cutoff in enumerate(cutoffs):
            total = 0
            for p, b in enumerate(s.transformed()[j]):
                for k, edge in enumerate(tb.DIFF):
                    c = np.linalg.inv(d.a[i] + b + cutoff**2 / 2 * np.outer(edge, edge))
                    total += np.linalg.det(c) ** 1.5 * (d.axis[i] @ c @ edge) ** 2 * w[i, p, k]
            assert v[idx, i, j] == pytest.approx(total * d.scale[i] * s.scale[j], abs=1.0e-13)
    # The fixed spin/isospin incoming state forbids a fully symmetric spatial part.
    zero = tb.Basis(np.eye(3)[None, :, :], [0], [[1.0, 0.0, 0.0]], None, 2)
    np.testing.assert_allclose(tb.insertion(d, zero, cutoffs, 1), 0, atol=1.0e-14)


@native
def test_separated_d_channels():
    intrinsic = list(tb.fb._intrinsic(nn.deuteron(1), nn.trinucleon(1), nn.trinucleon(1, True)))
    for spin in (2, 0, 1):
        b = tb.basis(intrinsic, [1.0e-6], 0, 13, spin)
        x = b.contraction
        n = x.T @ tb.central(b, 1)[0] @ x
        np.testing.assert_allclose(n, np.eye(len(n)), atol=1.0e-7)
    with pytest.raises(ValueError):
        tb.Basis([math.nan], [0], [[1, 1, 1]], None, 1)
