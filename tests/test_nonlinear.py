"""Numerical controls on the model connecting DFT to nuclear motion."""

import json
from pathlib import Path

import numpy as np
import pytest

from cf import approach, pair
from cf import nonlinear as nl

DATA = Path(__file__).resolve().parents[1] / "results/nonlinear"


def model(d=2.22):
    # Exactly quadratic non-Coulomb term with a stationary point at d.
    c = pair._COULOMB
    k = c / (2 * d**3)
    return dict(
        reference_a=d,
        material="fixture",
        points=[
            dict(
                r_a=r,
                delta_ev=c / r - c / d + k * (r * r - d * d),
                gradient_ev_a=2 * k * r - c / r**2,
            )
            for r in approach.radii(d)
        ],
    )


def test_point_coulomb_and_even_residual():
    rec = model()
    d = rec["reference_a"]
    x = np.geomspace(1e-7, d + 0.36, 1000)
    exact = nl.C / x - nl.C / d + nl.C / (2 * d**3) * (x * x - d * d)
    for method in ("direct", "early_join"):
        np.testing.assert_allclose(nl.Surface(rec, method)(x), exact, rtol=2e-14, atol=2e-14)
    assert nl.Surface(rec)(1e-10) * 1e-10 == pytest.approx(nl.C, rel=1e-8)


def test_actual_path_knots_and_joins():
    for name in ("PdD", "TiD2"):
        rec = json.loads((DATA / "paths" / f"{name}_+0.0000_4-5" / "surface.json").read_text())
        path = nl.Surface(rec)
        for p in rec["points"]:
            r = p["r_a"]
            assert path(r) == pytest.approx(p["delta_ev"], abs=1e-4)
            h = 1e-6
            g = (path(r + h) - path(r - h)) / (2 * h)
            assert g == pytest.approx(p["gradient_ev_a"], abs=2e-3)
        if name == "PdD":
            d = path.reference
            np.testing.assert_allclose(
                path(d + np.array([0.43, 1.2])), path(d - np.array([0.43, 1.2]))
            )
        for kind in ("direct", "quartic", "soft", "stiff", "early_join"):
            f = nl.Surface(rec, kind)
            for r in [f.inner, f.outer]:
                step = 1e-7
                assert abs((f(r + step) - 2 * f(r) + f(r - step)) / step) < 1.0e-3


def test_surface_guards():
    with pytest.raises(ValueError):
        nl.Surface(model(), "unknown")
    with pytest.raises(ValueError):
        nl.Surface(model(), "molecule")
    m = model()
    m["points"][0]["r_a"] = m["points"][1]["r_a"]
    with pytest.raises(ValueError):
        nl.Surface(m)
    with pytest.raises(ValueError):
        nl.Surface(model())(0)


def test_replay_titanium():
    task = next(t for t in approach.datasets() if t[3].name == "TiD2")
    rec, points = nl.load_path(DATA, task, verify=True)
    t, d = nl.run(rec)
    assert len(t) == 2 and len(d) == 4
    assert -102.0 < max(x["log10_gain"] for x in d) < -101.9
    assert t[1]["log10_rate_s"] > t[0]["log10_rate_s"]
    assert max(x["balance_error_ev"] for x in d) < 1e-12
    assert all(
        0 < x["input_ev"] and x["log10_gain"] < x["log10_subspace_gain_bound"] < 0 for x in d
    )
    mid = next(r for r in points if r["r_a"] == 1.1)
    assert mid["delta_ev"] == pytest.approx(1.7784, abs=0.001)


def test_wkb_diagnostic_against_coulomb_integral():
    from cf.barrier import action

    class Bare:
        reference = 2.0

        def __call__(self, r):
            return nl.C / r

    energy = nl.C / 1.37
    turn, edges, decades = action(Bare(), energy, [0.2, 0.4, 0.6, 1.1, 1.5])
    assert turn == pytest.approx(1.37)
    assert edges[0] == 0.2
    expected = np.pi * nl.C / (np.sqrt(energy * pair._KINETIC) * np.log(10))
    assert float(decades.sum()) == pytest.approx(expected, rel=1e-11)


def test_long_carrier_periods():
    # Expanded PdD has an especially narrow doublet on the coarse k mesh.
    for gap_mev, expected in [(38.0, 40), (6.88, 80), (1.56, 320)]:
        gap_ev = gap_mev * 1e-3
        assert nl.Mesh().steps_for_gap(gap_ev) == expected
        assert nl.Mesh(64, 0.0015, 160).steps_for_gap(gap_ev) == 4 * expected
        assert 2 * np.pi * nl.dynamics.HBAR / gap_ev / expected <= nl.MAX_STEP_FS
    assert nl.Mesh(steps=20).steps_for_gap(0.012) == 40
    with pytest.raises(ValueError):
        nl.Mesh(steps=0).steps_for_gap(0.025)
    for invalid in [0.0, -1.0, 1e-8, np.inf, np.nan]:
        with pytest.raises(ValueError):
            nl.Mesh().steps_for_gap(invalid)
