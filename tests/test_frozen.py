"""Γ-mode geometry, energy differences and units without an electronic solver."""

import json

import numpy as np
import pytest

from cf.frozen import primitive, summarize


def _point(u, curvature=9.0, quartic=0.0):
    # Deliberately make total energy constant to detect use of the wrong field.
    return {
        "lattice_a": 4.44,
        "displacement_a": u,
        "free_energy_ev": -1620.0 + 0.5 * curvature * u**2 + quartic * u**4,
        "energy_ev": -1619.0,
        "k_grid": 2,
        "mesh": [31] * 3,
        "cutoff_ha": 85.0,
        "multigrid": True,
        "smear_ev": 0.2,
        "pyscf": "test",
    }


def test_fluorite_primitive_and_opposite_motion():
    a, h = 4.44, 0.04
    lattice, base = primitive(a, 0.0)
    assert np.linalg.det(lattice) == pytest.approx(a**3 / 4)
    assert [symbol for symbol, _ in base] == ["Ti", "H", "H"]
    xyz = np.array([pos for _, pos in base])
    np.testing.assert_allclose(
        xyz @ np.linalg.inv(lattice), np.array([[0] * 3, [0.25] * 3, [0.75] * 3])
    )
    for step in (-h, h):
        other, shifted = primitive(a, step)
        np.testing.assert_array_equal(other, lattice)
        np.testing.assert_allclose(
            np.array([pos for _, pos in shifted]) - xyz, [[0, 0, 0], [step, 0, 0], [-step, 0, 0]]
        )


@pytest.mark.parametrize("a,u", [(0, 0), (4, -1), (4, 1), (np.nan, 0), (4, np.inf)])
def test_invalid_geometry(a, u):
    with pytest.raises(ValueError):
        primitive(a, u)


def test_harmonic_energy_and_mass_conversion():
    points = [_point(0.0), _point(0.04)]
    report = summarize(points)
    assert json.loads(json.dumps(report, allow_nan=False))["points"] == points
    assert report["curvature_ev_a2"] == pytest.approx(9.0)
    assert report["quantum_mev"] == pytest.approx(96.641123, rel=1e-7)
    assert not report["richardson"]


def test_remove_quartic_bias():
    points = [_point(x, quartic=50.0) for x in (0, 0.04, 0.08)]
    report = summarize(points)
    assert report["richardson"]
    assert report["finite_difference_curvatures_ev_a2"] == pytest.approx([9.16, 9.64])
    assert report["curvature_ev_a2"] == pytest.approx(9.0, abs=1e-9)


@pytest.mark.parametrize("curvature", [-5.0, 0.0])
def test_nonpositive_curvature_has_no_finite_positive_quantum(curvature):
    report = summarize([_point(0), _point(0.04, curvature)])
    assert report["curvature_ev_a2"] == pytest.approx(curvature)
    assert report["omega_squared_s2"] <= 0.0
    assert report["quantum_mev"] is None


@pytest.mark.parametrize(
    "grid", [[], [0], [0, 0], [0, -0.04], [0.02, 0.04], [0, 0.04, 0.09], [0] * 4]
)
def test_invalid_stencil(grid):
    with pytest.raises(ValueError):
        summarize([_point(x) for x in grid])


@pytest.mark.parametrize(
    "change",
    [
        {"smear_ev": 0.1},
        {"mesh": [45] * 3},
        {"k_grid": 3},
        {"lattice_a": 4.5},
        {"free_energy_ev": float("inf")},
    ],
)
def test_reject_inconsistent_energies(change):
    with pytest.raises(ValueError):
        summarize([_point(0), {**_point(0.04), **change}])
    with pytest.raises(ValueError):
        summarize([_point(0), {}])
