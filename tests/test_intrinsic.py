"""Independent checks of unprojected coupled bound states and their archives."""

import csv
import os
import shutil
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import simpson
from threadpoolctl import threadpool_limits

from cf import coupled_clusters, coupled_nn, intrinsic

ROOT = Path(__file__).resolve().parents[1] / "results/resolved/intrinsic"
native = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="a C++17 compiler is required to rebuild three-body matrix elements",
)


def test_deuteron_radial_solution_and_norm():
    fit = coupled_nn.calibrate()
    grid = np.linspace(0.0, 110, 11001)
    with threadpool_limits(limits=1):
        state = intrinsic.deuteron(fit, 33, widths=np.geomspace(0.28, 18, 33))
        actual = np.array(intrinsic.radial(state, grid))
    reference = np.array(coupled_nn.waves(fit, grid))
    overlap = simpson((actual * reference).sum(axis=0), x=grid)
    assert overlap == pytest.approx(1.0, abs=1.0e-10)
    ps, pd = simpson(actual**2, x=grid, axis=1)
    assert abs(ps + pd - 1) < 1.0e-10
    assert state.d_probability == pytest.approx(fit.d_probability, abs=1.0e-9)
    assert state.d_probability == pytest.approx(pd, abs=1.0e-10)
    assert state.energy == pytest.approx(-fit.binding_mev, abs=1.0e-9)


def test_deuteron_primitive_against_direct_integration():
    # Independent physical-r integration of both kinetic and potential blocks.
    fit = coupled_nn.calibrate()
    b = np.array([0.71, 1.42, 3.58])
    a = 1 / b[:, None] ** 2
    r = np.linspace(0.0, 100.0, 20001)[None, :]
    g = np.exp(-a * r**2 / 4)
    n, h = intrinsic._deuteron_matrices(fit, b)
    u = []
    v = fit.central * np.exp(-((fit.central_cutoff * r / 2) ** 2))
    t = fit.strength * r**2 * np.exp(-((fit.cutoff * r / 2) ** 2))

    def prod(x, y):
        return simpson(x[:, None, :] * y[None, :, :], x=r[0], axis=-1)

    for ell, s in [(0, slice(0, 3)), (2, slice(3, 6))]:
        p = r**ell * g
        f = p / np.sqrt(simpson((p * r) ** 2, x=r[0], axis=1))[:, None]
        u.append(f * r)
        du = f * (ell + 1 - a * r**2 / 2)
        k = coupled_nn.KINETIC * (prod(du, du) + ell * (ell + 1) * prod(f, f))
        np.testing.assert_allclose(n[s, s], prod(u[-1], u[-1]), rtol=1.0e-12)
        np.testing.assert_allclose(h[s, s], k + prod(u[-1], u[-1] * (v - ell * t)), atol=1.0e-12)
    np.testing.assert_allclose(h[:3, 3:], np.sqrt(8) * prod(t * u[0], u[1]), atol=1.0e-12)


@native
@pytest.mark.parametrize("charge", [0, 1])
def test_exact_mixed_axis_and_coupled_trimer(charge):
    # The earlier solver retained a redundant third D vector x1+x2.
    # Check equality of the full three-axis matrices, not just a bound energy.
    fit = coupled_nn.calibrate()
    with threadpool_limits(limits=1):
        ref = coupled_clusters.triple(fit, 5, charge)
        s, d = intrinsic._trimer_basis(5, charge, None)
        n, h = intrinsic._trimer_matrices(fit, charge, intrinsic.THREE_BODY, 1, s, d)
        state = intrinsic.trimer(fit, 5, charge)
        split = len(s.labels)
        transform = np.zeros((len(n), len(ref.norm)))
        transform[:split, :split] = np.eye(split)
        for row in range(split // 2):
            start = split + 2 * row
            col = split + 3 * row
            var = 1 / np.diag(d.a[2 * row])[:2]
            transform[start : start + 2, col : col + 2] = np.eye(2)
            transform[start : start + 2, col + 2] = var / var.sum()
        np.testing.assert_allclose(transform.T @ n @ transform, ref.norm, atol=2.0e-14)
        matrix = ref.h + intrinsic.THREE_BODY * ref.force
        np.testing.assert_allclose(transform.T @ h @ transform, matrix, atol=2.0e-12)
        c, _, pd, _ = coupled_clusters._bound(ref, intrinsic.THREE_BODY)
        assert state.energy == pytest.approx(c.energy, abs=1.0e-8)
        assert state.d_probability == pytest.approx(pd, abs=1.0e-9)
        # Restore the omitted third axis with zero coefficient.
        vector = np.r_[
            state.s.coeff,
            np.column_stack((state.d.coeff.reshape(-1, 2), np.zeros(split // 2))).ravel(),
        ]
        assert vector @ ref.norm @ vector == pytest.approx(1.0, abs=1.0e-10)
        np.testing.assert_allclose((matrix - c.energy * ref.norm) @ vector, 0, atol=1.0e-8)
        assert state.s.coeff @ n[:split, :split] @ state.s.coeff == pytest.approx(
            1.0 - pd, abs=1.0e-9
        )


def test_state_roundtrip_and_input_checks(tmp_path):
    fit = coupled_nn.calibrate()
    for count, widths in intrinsic.COMPACT_D.items():
        state = intrinsic.deuteron(fit, count, widths=widths)
        intrinsic.save(tmp_path / "check.npz", state)
        restored = intrinsic.load(tmp_path / "check.npz")
        np.testing.assert_array_equal(state.vector, restored.vector)
        assert state.energy == restored.energy
        assert 0 < state.energy + fit.binding_mev < 0.004
    with pytest.raises(ValueError):
        intrinsic.deuteron(fit, 2, widths=[1.0, 0.0])
    with pytest.raises(ValueError):
        intrinsic.trimer(fit, 3, 2)
    with pytest.raises(ValueError):
        intrinsic.trimer(fit, 3, 0, correlations=[(1.0, 2.0, 1.0)])
    with pytest.raises(ValueError):
        intrinsic.radial(state, [-1, 1])


def test_archived_states():
    for name, expected in [("convergence", 21), ("compact", 12)]:
        with (ROOT / f"{name}.csv").open() as f:
            rows = list(csv.DictReader(f))
        assert len(rows) == expected
        assert len({r["file"] for r in rows}) == expected
        for row in rows:
            state = intrinsic.load(ROOT / row["file"])
            assert state.energy == float(row["energy_mev"])
            assert 0 < state.d_probability == float(row["d_probability"]) < 1
            assert np.isfinite(state.vector).all()
            assert np.linalg.norm(state.d.coeff) > 0
            assert len(state.vector) == int(row["n_s"]) + int(row["n_d"])
            if row["state"] == "d":
                assert state.s.widths.shape[1] == 1
            else:
                assert state.s.widths.shape[1] == 2
                assert float(row["force_mev"]) == intrinsic.THREE_BODY
                assert np.all(state.d.labels == (1 if row["state"] == "t" else 3))
            assert 0 < state.rank <= len(state.vector)
            if name == "convergence" and row["change_mev"]:
                assert float(row["change_mev"]) < 1.0e-6
        if name == "convergence":
            assert float(rows[4]["ode_distance"]) < 1.0e-6
