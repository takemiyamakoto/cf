"""Direct finite potentials, a shell propagation bound and coherent flux replay."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

from cf import (
    approach,
    coupled,
    dynamics,
    exterior,
    inner,
    nonlinear,
    pair,
    study,
    surface_transport,
)
from cf import plateau_transport as audit

RESULTS = Path(__file__).resolve().parents[1] / "results"


@pytest.fixture(scope="module")
def record():
    return inner.load_path(RESULTS / "inner", RESULTS / "nonlinear", next(approach.datasets()))


def test_potential_and_variable_coefficient_bound(record):
    row = audit.survey(record)
    surface = inner.Surface(record)
    v = surface.finite(np.linspace(40, 44, 501) * 1e-5)
    assert row["span_ev"] == pytest.approx(np.ptp(v), abs=1e-13)
    assert row["finite_42_ev"] == pytest.approx(v[250], abs=1e-13)
    assert row["span_over_min_coulomb"] == pytest.approx(np.ptp(v) * 44e-5 / pair._COULOMB)

    def transfer(frozen):
        def ode(t, y):
            r = (40 + 4 * t) * 1e-5
            finite = v[0] if frozen else surface.finite(r)
            f = (4e-5) ** 2 * (pair._COULOMB / r + finite - v[0] - 50) / pair._KINETIC
            return [y[2], y[3], f * y[0], f * y[1]]

        sol = solve_ivp(ode, (0, 1), [1, 0, 0, 1], method="DOP853", atol=1e-15, rtol=1e-13)
        assert sol.success
        return sol.y[:, -1].reshape(2, 2)

    error = np.linalg.norm(transfer(True) - transfer(False), np.inf)
    assert 0 < error < row["dd_transfer_bound_inf"] < 4e-11
    assert audit._transfer_bound(0) == 0


def test_interior_extrema_are_counted(record, monkeypatch):
    # The maximum is halfway between two sampled radii.
    r = np.array([40, 44]) * 1e-5
    x = r * 1e5 - 42.5
    curve = CubicHermiteSpline(r, -(x**2), -2e5 * x)
    surface = SimpleNamespace(variant="direct", curve=curve, finite=curve)
    monkeypatch.setattr(audit.inner, "Surface", lambda *_: surface)
    assert audit.survey(record)["span_ev"] == pytest.approx(2.5**2)


def test_changes_keep_separate_spin_and_partial_rates():
    drive, thermal = np.ones((4, 6)), np.ones((2, 6))
    a, t = drive.copy(), thermal.copy()
    a[1, :2] = [1.2, 0.8]
    t[0, 4] = 0.7
    result = audit._changes((a, t), (drive, thermal), [4.0, 3.0])
    assert result["max_driven_events_change_pct"] == 0
    assert result["max_driven_gain_change_pct"] == pytest.approx(20 / 21)
    assert result["max_driven_j0_gain_change_pct"] == pytest.approx(20 / 7)
    assert result["max_driven_j2_gain_change_pct"] == 0
    assert result["max_driven_partial_change_pct"] == pytest.approx(20)
    assert result["max_thermal_partial_change_pct"] == pytest.approx(30)
    assert result["max_thermal_rate_change_pct"] == pytest.approx(5)
    t[0, 0] = np.nan
    with pytest.raises(ValueError, match="positive"):
        audit._changes((a, t), (drive, thermal), [4.0, 3.0])


def test_native_replay_on_a_prior_archived_solution(tmp_path, record, monkeypatch):
    # Construct two equivalent microscopic surfaces without using any plateau output.
    monkeypatch.setattr(audit, "RADII", (40, 42))
    old = coupled.load(RESULTS / "interior/expanded/scattering/primary.npz")
    native = tmp_path / "native"
    native.mkdir()
    sequence = []
    for r in audit.RADII:
        trial = tuple(surface_transport.relocate(b, r) for b in old)
        coupled.save(native / f"r{r}.npz", trial)
        coupled.save(
            tmp_path / f"s{r}.npz", tuple(surface_transport.relocate(b, 40) for b in trial)
        )
        sequence.append(dict(series="join", size=r, case=f"s{r}"))
    study.save_csv(tmp_path / "sequence.csv", sequence)
    models = audit._models(tmp_path, native)
    surface = inner.Surface(record)
    spectrum, _, _ = nonlinear.spectrum(surface)
    weights = dynamics.gibbs(spectrum.energies_ev, 300)
    density = 1e-13 * np.outer(np.sqrt(weights), np.sqrt(weights))
    state = SimpleNamespace(
        radius=40.0,
        transfer=exterior.transport(spectrum, surface, 40),
        energies_ev=spectrum.energies_ev,
        observe=lambda phase: (density, {"duration_fs": 100.0}),
    )
    monkeypatch.setattr(audit.extended_replay.Trajectory, "load", lambda *_: state)
    rates = []
    same, moved = audit._native_rows(record, models, tmp_path, rates=rates)
    assert len(rates) == 12
    assert sum(r["mode"] == "driven" for r in rates) == 8
    assert {r["native_fm"] for r in rates} == {40, 42}
    for r in rates:
        assert 10 ** r["log10_rate_s"] == pytest.approx(
            10 ** r["log10_p_s"] + 10 ** r["log10_n_s"], rel=1e-12, abs=0
        )
    assert all(v == 0 for k, v in same.items() if k.endswith("_pct"))
    assert (moved["drives"], moved["temperatures"]) == (4, 2)
    # The microscopic and exterior kinetics differ, even for the same input wave.
    assert 0.009 < moved["max_driven_events_change_pct"] < 0.012
    assert 0.009 < moved["max_thermal_rate_change_pct"] < 0.012
