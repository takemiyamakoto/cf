"""Nonperturbative poles, threshold matching, weak-coupling limit and currents."""

import csv
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from cf import coupled as c
from cf import coupled_basis as cb
from cf import coupled_nn, coupled_study, fixed_iteration, tensor, tensor_basis, tensor_benchmark
from cf import four_body as fb
from cf import tensor_radial as radial

ROOT = Path(__file__).resolve().parents[1] / "results/coupled"
native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="rebuilding internal kernels needs C++17",
)


@pytest.mark.parametrize("j", [0, 2])
def test_full_collision_unitarity_and_reciprocity(j):
    s = c.load(ROOT / "scattering/primary.npz")[j // 2]
    e = 1.0e-3
    d = s.derivative(e)
    np.testing.assert_allclose(d, d.T, atol=1.0e-11)
    # Construct incoming and outgoing waves in every asymptotic product.
    # Reflect the elastic D waves exactly as in the crystal boundary.
    out = np.full(len(s.channels), radial.dd_slope(s.radius, e), complex)
    out[0] = tensor_benchmark.entrance(s.radius, e)[0]
    out[s.products] = np.tile(
        (radial.outgoing if j else fb.outgoing)(s.radius, e + s.release), len(s.products) // 2
    )
    y = out * fb.KAPPA[s.channels]
    root = np.sqrt(y.imag)
    u = np.eye(len(y)) + 2j * np.outer(root, root) * np.linalg.inv(d - np.diag(y))
    np.testing.assert_allclose(u.T, u, atol=2.0e-12)
    np.testing.assert_allclose(u.conj().T @ u, np.eye(len(y)), atol=5.0e-12)
    L, beta, _ = s.react(e)
    p = 4 * out[0].imag * beta / abs(out[0] - L) ** 2
    np.testing.assert_allclose(abs(u[s.products, 0]) ** 2, p, rtol=1.0e-9, atol=0.0)


def test_alpha_strength():
    rng = np.random.default_rng(733)
    a = rng.normal(size=(12, 12))
    h = a + a.T
    b = rng.normal(size=(12, 12))
    v = b @ b.T + np.eye(12)
    for target in (-2.0, -11.0):
        force = c.four_body_fit(h, v, target)
        assert np.linalg.eigvalsh(h + force * v)[0] == pytest.approx(target, abs=2.0e-10)


@native
@pytest.mark.parametrize("ell,spin", [(0, 0), (0, 2), (2, 0), (2, 1), (2, 2)])
def test_hyperradial_operator(ell, spin):
    rng = np.random.default_rng(851)
    a = rng.normal(size=(5, 3, 3))
    a = a @ a.transpose(0, 2, 1) + 0.5 * np.eye(3)
    axis = rng.normal(size=(5, 3))
    labels = np.arange(5) % len(tensor_basis.states(spin))
    base = tensor_basis.Basis(a, labels, axis, None, spin)
    operator = cb.hyperradial(base, ell, [2.0, 2.6], 2)
    for v, r in zip(operator, (2.0, 2.6), strict=True):
        # Multiply each of the two Gaussian states by half the local force.
        shifted = tensor_basis.Basis(a + np.eye(3) / r**2, labels, axis, None, spin)

        def scale(b):
            if ell:
                return cb.dd._scale(b)
            return (8 * np.linalg.det(b.a)) ** 0.75

        ratio = scale(base) / scale(shifted)
        ref = cb.central(shifted, ell, 1)[0] * np.outer(ratio, ratio)
        assert np.linalg.eigvalsh(v)[0] > -1.0e-12
        np.testing.assert_allclose(v, ref, atol=1.0e-13)


@native
def test_born_limit_and_strong_iteration():
    # Keep the same reference as the earlier solver. Only the multiplier
    # of its two Hermitian off-diagonal blocks changes.
    space = tensor_basis.space(5, 3, 10, 14, largest=9.0, cutoffs=(1.29624,), jobs=2)
    p = tensor.Problem.build(space, num=40)
    s = fb.Surface(np.arange(3.0), np.eye(3), p.release, 40.0, 1.0, 3)
    energies = np.array([0.0, 4.0e-5])
    (_, loss, amp), _ = p.solve(energies)
    multiplier = 1.0e-4
    _, weak = fixed_iteration.iterate(p, s, multiplier)
    _, beta, b = weak.react(energies)
    np.testing.assert_allclose(b / multiplier, amp, rtol=2.0e-5)
    np.testing.assert_allclose(beta / multiplier**2, loss, rtol=4.0e-5)
    _, strong = fixed_iteration.iterate(p, s)
    assert np.max(abs(strong.react(energies)[2] / amp - 1)) > 1.0e-3


@native
def test_internal_resolvent():
    # Solve the full sourced matrix independently of the surface pole archive.
    settings = (6, 4, 10, 25, 13, 10.0)
    fit = coupled_nn.calibrate()
    raw = cb.primitives(settings, [fit.cutoff], jobs=2)
    model = c.contract(settings, raw, fit, 0)
    blocks = c.blocks(model, num=40)
    pair, _ = c.diagonalize(model, blocks)
    for s in pair:
        h, u = c.assemble(model, blocks, s.J)
        e = 40.0e-6
        out = np.full(len(s.channels), radial.dd_slope(s.radius, e), complex)
        out[0] = 0.0
        out[s.products] = np.tile(
            (radial.outgoing if s.J else fb.outgoing)(s.radius, e + s.release), len(s.products) // 2
        )
        a = h - e * np.eye(len(h)) - u.T @ np.diag(fb.KAPPA[s.channels] * out) @ u
        wave = u @ np.linalg.solve(a, u[0])
        L, _, amp = s.react(e)
        np.testing.assert_allclose(wave[s.products] / wave[0], amp, rtol=1.0e-8)
        np.testing.assert_allclose(1 / (fb.KAPPA[0] * wave[0]), L, rtol=1.0e-8)
        if s.J == 2:
            # The first block communicates with products only through V_SD.
            zero, _ = c.diagonalize(model, blocks, sd_scale=0.0)
            assert np.max(abs(zero[1].react(e)[2])) < 1.0e-12


def test_archived_calibrations(tmp_path):
    with (ROOT / "scattering/convergence.csv").open() as f:
        rows = {r["case"]: r for r in csv.DictReader(f)}
    assert set(rows) == {x.name for x in coupled_study.CASES}
    for label, row in rows.items():
        a, b = c.load(ROOT / f"scattering/{label}.npz")
        assert a.J == 0 and b.J == 2 and not a.fixed and not b.fixed
        assert a.channels.tolist() == [0, 1, 2, 0]
        assert b.channels.tolist() == [0, 0, 1, 2, 1, 2, 0]
        assert float(row["triton_mev"]) == pytest.approx(8.48, abs=1.0e-8)
        assert np.all(a.release == b.release)
        if label != "no_four":
            assert -a.poles[0] + 2 * float(row["binding_mev"]) == pytest.approx(28.3, abs=1.0e-7)
        for s in (a, b):
            assert np.all(np.diff(s.poles) > 0)
            with pytest.raises(ValueError):
                s.react(-1.0e-6)
    pair = c.load(ROOT / "fixed/scattering/primary.npz")
    c.save(tmp_path / "fixed.npz", pair)
    x, y = c.load(tmp_path / "fixed.npz")
    assert x.fixed and y.fixed
    assert len(x.channels) == 3 and len(y.channels) == 6
    singlet = fb.load(ROOT.parent / "nuclear/scattering/primary.npz")
    np.testing.assert_allclose(x.react(0.0)[1], singlet.react(0.0)[1], rtol=1.0e-10)
