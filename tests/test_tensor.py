"""Tensor source, outgoing current, free beam normalization, and archive checks."""

import csv
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from cf import four_body as fb
from cf import tensor, tensor_basis, tensor_benchmark

DATA = Path(__file__).resolve().parents[1] / "results/tensor/scattering"


def test_direct_complex_resolvent():
    rng = np.random.default_rng(2937)
    block = tensor.Interior(np.linspace(-2, 8, 40), rng.normal(size=(3, 40)), np.eye(40), 1.0, 3)
    energy = np.linspace(0, 0.04, 5)
    source = rng.normal(size=(len(energy), len(block.poles)))
    logder = np.tile([-1.0, -0.4 + 2.3j, 2.8j], (len(energy), 1))
    b, feedback = tensor.outgoing_response(block, energy, source, logder)
    for i, e in enumerate(energy):
        mat = np.diag(block.poles - e) - block.edge.T @ np.diag(logder[i]) @ block.edge
        psi = np.linalg.solve(mat, -source[i])
        np.testing.assert_allclose(block.edge @ psi, b[i], rtol=1.0e-11)
        assert source[i] @ psi == pytest.approx(feedback[i], rel=1.0e-11)
        assert -feedback[i].imag == pytest.approx(abs(b[i]) ** 2 @ logder[i].imag, rel=1.0e-11)


def test_first_order_scaling():
    model = tensor.load(DATA / "primary.npz")
    energies = np.linspace(0.0, 1.0e-4, 10).reshape(2, 5)
    L, beta, b = model.react(energies)
    assert beta.shape == b.shape == (2, 5, 4)
    for name, ratio in (("eta_low", 0.0252 / 0.0256), ("eta_high", 0.026 / 0.0256)):
        alt = tensor.load(DATA / f"{name}.npz")
        other, loss, amp = alt.react(energies)
        np.testing.assert_allclose(other.real, L.real, rtol=1.0e-10)
        np.testing.assert_allclose(amp, b * ratio, rtol=2.0e-8)
        np.testing.assert_allclose(loss, beta * ratio**2, rtol=2.0e-8)
        np.testing.assert_allclose(other.imag, -loss.sum(axis=-1))
    for e in (-1.0e-7, 1.01e-4, np.nan):
        with pytest.raises(ValueError):
            model.react(e)


def test_free_scattering_normalization():
    model = tensor.load(DATA / "primary.npz")
    _, limit = tensor.threshold(model)
    with (DATA / "beam.csv").open() as f:
        beam = list(csv.DictReader(f))
    for row in beam[:2]:
        e = float(row["energy_kev"]) / 1000
        L, beta, _ = model.react(e)
        direct = tensor_benchmark.factors(model.radius, e, L, beta, 2)
        reference = np.array([float(row[k + "_kev_b"]) for k in tensor.BRANCHES])
        np.testing.assert_allclose(direct, reference, rtol=1.0e-7)
        if e < 1.0e-5:
            np.testing.assert_allclose(direct, limit, rtol=1.0e-5)
    # Varying the surface should not materially change the free-space result.
    for name in ("r32", "r48"):
        _, q = tensor.threshold(tensor.load(DATA / f"{name}.npz"))
        np.testing.assert_allclose(q, limit, rtol=0.005)


def test_archive_flux_and_provenance(tmp_path):
    with (DATA / "convergence.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({p.stem for p in DATA.glob("*.npz")}) == 16
    for row in rows:
        s = tensor.load(DATA / (row["case"] + ".npz"))
        assert float(row["interpolation_error"]) < 1.0e-7
        assert float(row["flux_residual_fm_inv"]) < 1.0e-13
        assert np.all(s.real > 0)
        assert np.all(abs(s.amplitude) > 0)
        np.testing.assert_allclose(
            tensor.threshold(s)[1], [float(row[k + "_kev_b"]) for k in tensor.BRANCHES], rtol=1.0e-8
        )
    s.save(tmp_path / "check.npz")
    restored = tensor.load(tmp_path / "check.npz")
    np.testing.assert_array_equal(s.amplitude, restored.amplitude)
    with pytest.raises(ValueError):
        tensor.Response(s.radius, s.release, s.grid, s.real, s.amplitude[:, :2])


@pytest.mark.skipif(shutil.which(os.environ.get("CXX", "c++")) is None, reason="C++17 required")
def test_microscopic_zero_tensor():
    # A tiny independent calculation exercises all matrices and projections.
    # No reaction is possible from ⁵S₂ without the spin-changing interaction.
    space = tensor_basis.space(5, 3, 9, 20, largest=9.0, cutoffs=(1.29624,), jobs=2)
    p = tensor.Problem.build(space, num=40)
    (L, beta, amp), forward = p.solve([0.0, 4.0e-5], eta=0.0)
    assert np.all(L.real > 0)
    for v in [L.imag, beta, amp, forward]:
        np.testing.assert_array_equal(v, np.zeros_like(v))
    (L, beta, amp), forward = p.solve([0.0, 4.0e-5])
    assert (beta > 0).all()
    np.testing.assert_allclose(-forward.imag, beta.sum(axis=1), rtol=1.0e-9)
    np.testing.assert_allclose(-L.imag, beta.sum(axis=1))
    assert np.all(p.release > 0)
    np.testing.assert_allclose(
        p.release[0] - p.release[1], fb.nn.trinucleon(3, True).energy - fb.nn.trinucleon(3).energy
    )
