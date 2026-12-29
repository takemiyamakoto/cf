"""Cross-check refittable four-body blocks and the embedded three-body problem."""

import math
import os
import shutil
from itertools import combinations, permutations

import numpy as np
import pytest

from cf import coupled_basis as cb
from cf import pionless as nn
from cf import tensor_basis as tb

native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="a C++17 compiler is required to regenerate kernels",
)


def _basis(spin, spectator=None):
    rng = np.random.default_rng(812 + spin)
    a = rng.normal(size=(6, 3, 3))
    a = a @ a.transpose(0, 2, 1) + np.eye(3) / 2
    axis = rng.normal(size=(6, 3))
    labels = np.arange(6) % len(tb.states(spin))
    if spectator is not None:
        # A normalized scalar fourth-particle Gaussian, independent of all
        # active coordinates. The kinetic energy to subtract is 3κ/4.
        a[:, 2, :] = a[:, :, 2] = 0
        a[:, 2, 2] = 0.5
        axis[:, 2] = 0
        if spin == 0:
            labels = labels % 2 + 2 * spectator
    return tb.Basis(a, labels, axis, None, spin)


@native
@pytest.mark.parametrize("ell,spin", [(0, 0), (0, 2), (2, 0), (2, 1)])
def test_refittable_central(ell, spin):
    b = _basis(spin)
    cutoff = 1.23
    n, h, t, three = cb.central(b, ell, 2, central_cutoff=cutoff)
    for vt, v3 in [(-65.0, 0.0), (0.0, 22.0)]:
        params = np.array(nn.INTERACTION)
        params[3], params[4], params[6] = vt, v3, cutoff**2 / 2
        if ell:
            metric, full = tb.central(b, 1, interaction=params)
        else:
            metric, full = nn.matrices(b.a, b.labels, params, states=tb.states(spin))
        np.testing.assert_allclose(n, metric, rtol=1e-13, atol=1e-14)
        np.testing.assert_allclose(h + vt * t + v3 * three, full, rtol=1e-12, atol=1e-12)


@native
@pytest.mark.parametrize("spectator", [0, 1])
def test_scalar_spectator(spectator):
    s = _basis(0, spectator)
    n, h, t, three = cb.central(s, 0, 2, spectator=spectator)
    for vt, v3 in [(-61.0, 0.0), (0.0, 18.0)]:
        params = np.array(nn.INTERACTION)
        params[3:5] = [vt, v3]
        metric, full = nn.matrices(s.a[:, :2, :2], s.labels, params)
        np.testing.assert_allclose(n, metric, atol=1e-14)
        np.testing.assert_allclose(h + vt * t + v3 * three, full, rtol=1e-12, atol=1e-12)


@native
@pytest.mark.parametrize("spin", [0, 1])
def test_sd_previous_transfer(spin):
    # Both transition normalizations must agree with the earlier M=2 calculation.
    d, s = _basis(spin), _basis(2)
    cutoffs = [0, 1.29624]
    np.testing.assert_allclose(
        cb.sd(d, s, cutoffs, 2), tb.insertion(d, s, cutoffs, 1), rtol=1e-12, atol=1e-14
    )


@pytest.mark.parametrize("J", [0, 2])
def test_sd_quintet_angular(J):
    # Fix M=J and project the double spin flip onto Y₂₂. Its angular
    # coefficient √(24/5) is multiplied by √15 for the radial D moment.
    w = cb.sd_weights(2, J)[0]
    idx = np.arange(16).reshape((2,) * 4)
    for k, (s, t) in enumerate(tb.states(J)):
        for p, perm in enumerate(permutations(range(4))):
            order = idx.transpose(perm).ravel()
            sign = np.linalg.det(np.eye(4)[list(perm)])
            for e, (i, j) in enumerate(tb.PAIRS):
                ex = idx.swapaxes(i, j).ravel()
                iso = tb.INCOMING[0][1] @ (t[order] - t[order][ex]) / 2
                if J == 0:
                    # S=0 ket with spins i,j up, the other two down.
                    spin = s[order][15 - (8 >> i) - (8 >> j)] / np.sqrt(1 / 5)
                else:
                    # Fully polarized ket, quintet m_S=0 bra.
                    spin = 1 / np.sqrt(6) / np.sqrt(2 / 7)
                expected = sign * np.sqrt(72) * iso * spin / 24
                assert w[k, p, e] == pytest.approx(expected, abs=2e-15)


def _normal(a, b):
    return (4 ** len(a) * np.linalg.det(a) * np.linalg.det(b)) ** 0.75


def _variance(a, u):
    return u @ np.linalg.solve(a, u) / 2


def _quartet(d, i, j, spectator):
    # Directly use a three-spin quartet or four-spin quintet, with no inert
    # coordinate. Pair spin is triplet and the three-body spin projector vanishes.
    n = 4 if spectator is None else 3
    if n == 3:
        iso = nn.spin_states(3)[2 * spectator + 1][1]
    else:
        iso = tb.INCOMING[0][1]
    a, b = d.a[[i, j], : n - 1, : n - 1]
    u, v = d.axis[[i, j], : n - 1]
    scale = _normal(a, b) / (_variance(a, u) * _variance(b, v))
    jac = nn.jacobi(n)
    idx = np.arange(2**n).reshape((2,) * n)
    norm = h = triplet = 0.0
    for perm in permutations(range(n)):
        sign = np.linalg.det(np.eye(n)[list(perm)]) / math.factorial(n)
        rot = jac[:, perm] @ jac.T
        ket = rot.T @ b @ rot
        axis = rot.T @ v
        st = iso[idx.transpose(perm).ravel()]
        c = np.linalg.inv(a + ket)
        z = u @ c @ axis
        fac = sign * scale * np.linalg.det(c) ** 1.5
        norm += fac * (iso @ st) * z**2
        h += (
            nn.KIN
            * fac
            * (iso @ st)
            * (3 * np.trace(a @ c @ ket) * z**2 + 4 * z * u @ c @ ket @ a @ c @ axis)
        )
        for left, r in combinations(range(n), 2):
            edge = jac[:, left] - jac[:, r]
            ex = idx.swapaxes(left, r).ravel()
            pt = iso @ (st - st[ex]) / 2
            updated = np.linalg.inv(a + ket + nn.INTERACTION[6] * np.outer(edge, edge))
            triplet += sign * scale * pt * np.linalg.det(updated) ** 1.5 * (u @ updated @ axis) ** 2
            pp = (idx.ravel() & ((1 << (n - left - 1)) + (1 << (n - r - 1)))) == 0
            q = edge @ c @ edge
            y = (u @ c @ edge) * (axis @ c @ edge) / q
            h += (
                nn.COULOMB
                * fac
                * (iso @ (st * pp))
                * np.sqrt(2 / (np.pi * q))
                * (z**2 - 2 * z * y / 3 + y**2 / 5)
            )
    return norm, h, triplet, 0.0


@native
@pytest.mark.parametrize("spectator", [None, 0, 1])
def test_quintet_central(spectator):
    d = _basis(2, spectator)
    blocks = cb.central(d, 2, 2, spectator=spectator)
    for i, j in [(0, 0), (1, 3), (4, 5)]:
        expected = _quartet(d, i, j, spectator)
        np.testing.assert_allclose([v[i, j] for v in blocks], expected, rtol=1e-12, atol=2e-12)


def _active_tensor(d, s, i, j, spectator, cutoff, dd):
    # No fourth spin, charge or Jacobi coordinate. Couple L=2 and S=3/2
    # directly to J=1/2 and use a three-body antisymmetrizer of order six.
    a, u = d.a[i, :2, :2], d.axis[i, :2]
    b, v = s.a[j, :2, :2], s.axis[j, :2]
    iso = nn.spin_states(3)[2 * spectator + 1][1]
    scale = _normal(a, b) / _variance(a, u)
    if dd:
        scale /= _variance(b, v)
        isok = iso
    else:
        spin, isok = nn.spin_states(3)[s.labels[j]]
    idx = np.arange(8).reshape((2,) * 3)
    jac = nn.jacobi(3)
    out = 0.0
    for perm in permutations(range(3)):
        sign = np.linalg.det(np.eye(3)[list(perm)]) / 6
        order = idx.transpose(perm).ravel()
        t = isok[order]
        rot = jac[:, perm] @ jac.T
        for p, q in combinations(range(3), 2):
            ex = idx.swapaxes(p, q).ravel()
            pt = iso @ (t - t[ex]) / 2
            edge = jac[:, p] - jac[:, q]
            c = np.linalg.inv(a + rot.T @ b @ rot + cutoff**2 / 2 * np.outer(edge, edge))
            f = u @ c @ edge
            if dd:
                # At fixed pair direction the two M=±1/2 components have
                # |CG|²=1/5 and ⟨3σ_iz σ_jz - σ_i·σ_j⟩ = -2.
                y = rot.T @ v
                coeff = -2 * 7 * (u @ c @ y) * f * (y @ c @ edge)
            else:
                # In the M=1/2 double-flip projection, the unflipped spin
                # must already be down. C(2,2;3/2,-3/2|1/2,1/2) = √(2/5).
                which = 7 - (4 >> p) - (4 >> q)
                coeff = np.sqrt(72) * spin[order][which] * f**2 / np.sqrt(2 / 5)
            out += sign * pt * np.linalg.det(c) ** 1.5 * coeff
    return scale * out


@native
@pytest.mark.parametrize("spectator", [0, 1])
def test_three_body_tensors(spectator):
    d, s = _basis(2, spectator), _basis(0, spectator)
    cutoffs = [0.9, 1.29624]
    sd = cb.sd(d, s, cutoffs, 2, spectator=spectator)
    dd = cb.three_dd(d, cutoffs, 2)
    assert np.max(abs(sd)) > 1e-3 and np.max(abs(dd)) > 1e-3
    for i, j in [(0, 0), (1, 3), (4, 2)]:
        for m, cutoff in enumerate(cutoffs):
            for values, ket, is_dd in [(sd, s, False), (dd, d, True)]:
                expected = _active_tensor(d, ket, i, j, spectator, cutoff, is_dd)
                assert values[m, i, j] == pytest.approx(expected, abs=2e-13, rel=1e-12)


@native
def test_trinucleon_calibration_by_eliminating_d_waves():
    from threadpoolctl import threadpool_limits

    from cf import coupled_clusters as cc
    from cf import coupled_nn

    # A small basis suffices to check the fit algebra, without treating its
    # individual fitted couplings or probabilities as converged observables.
    with threadpool_limits(limits=1):
        fit = coupled_nn.calibrate()
        clusters = cc.clusters(fit, 6, 4)
        assert clusters.thresholds[1] == pytest.approx(-cc.TRITON, abs=1e-9)
        assert clusters.thresholds[1] < clusters.thresholds[2] < clusters.thresholds[0]
        for charge in (0, 1):
            tr = cc.triple(fit, 4, charge)
            c = clusters.intrinsic[charge + 1]
            split = len(tr.labels)
            full = tr.h + clusters.force * tr.force
            h = full - c.energy * tr.norm
            # Solve D from the supplied S projection, with no access to the
            # full eigenvector. The S-space Schur complement must be positive
            # semidefinite and annihilate this vector at the lowest pole.
            xd = tr.x[split:, tr.xs.shape[1] :]
            g = xd.T @ h[split:, split:] @ xd
            assert np.linalg.eigvalsh(g)[0] > 0
            response = -xd @ np.linalg.solve(g, xd.T @ h[split:, :split])
            schur = h[:split, :split] + h[:split, split:] @ response
            ev = np.linalg.eigvalsh(tr.xs.T @ schur @ tr.xs)
            assert abs(ev[0]) < 1e-8 < ev[1]
            u = c.coeff
            psi = np.r_[u, response @ u]
            np.testing.assert_allclose(h @ psi, 0, atol=1e-9)
            np.testing.assert_allclose(u @ tr.norm[:split, :split] @ u, 1, atol=1e-11, rtol=0)
            np.testing.assert_allclose(
                u @ full[:split, :split] @ u, clusters.projected[charge + 1], atol=1e-10, rtol=0
            )
            probability = 1 - 1 / (psi @ tr.norm @ psi)
            assert 0 < probability < 1
            assert probability == pytest.approx(clusters.probabilities[charge + 1], abs=1e-10)


def test_rejects_unseparated_spectator():
    with pytest.raises(ValueError, match="spectator"):
        cb.central(_basis(2), 2, 1, spectator=0)
