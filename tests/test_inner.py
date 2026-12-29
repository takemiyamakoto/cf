"""Short-range electronic interpolation, matched controls and offline replay."""

import csv
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from cf import approach, inner, nonlinear, qe

OUTER = Path(__file__).resolve().parents[1] / "results" / "nonlinear"


@lru_cache
def _task(material="TiD2"):
    return next(t for t in approach.datasets() if t[3].name == material)


def _fixture(material="TiD2", offset=0.0):
    """Use an analytic *finite* inner energy atop a real archived outer path."""
    record, _ = nonlinear.load_path(OUTER, _task(material))
    e = record["inner"] = {k: record[k] for k in ("material", "pair", "strain", "reference_a")}
    ne = sum(qe.ELECTRONS[s] for s in _task(material)[3].atoms.get_chemical_symbols())
    e.update(kpoint="Gamma", xc="PBE", temperature_ev=0.2, multiplicity=record["multiplicity"])
    e["points"] = [
        dict(
            r_a=r,
            finite_ha=offset + 3 * r * r,
            converged=True,
            electronic_free_ha=3 * r * r,
            one_body_ha=3 * r * r,
            regular_ion_ha=offset,
            hartree_ha=0,
            xc_ha=0,
            entropy_kb=0,
            residual_ha=1e-8,
            electrons=ne,
            quadrature_e=ne + 0.01,
        )
        for r in inner.RADII
    ]
    return record


def _read(file):
    with file.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("variant", ["direct", "join040", "cubic"])
@pytest.mark.parametrize("material", ["PdD", "TiD2"])
def test_knots_energy_zero_and_matching(material, variant):
    rec = _fixture(material)
    s = inner.Surface(rec, variant)
    old = nonlinear.Surface(rec)
    r = np.array([x for x in inner.RADII if x <= s.join])
    expected = old(s.join) - inner.C / s.join + 3 * qe.HA_EV * (r * r - s.join**2)
    np.testing.assert_allclose(s.finite(r), expected, rtol=1e-13)
    np.testing.assert_allclose(s(r[1:]), expected[1:] + inner.C / r[1:], rtol=1e-13)
    assert s.curve(0, 1) == pytest.approx(0.0, abs=1e-14)
    assert s(1e-12) * 1e-12 == pytest.approx(inner.C, abs=1e-9)
    assert s(s.join - 1e-10) == pytest.approx(old(s.join), abs=1e-7)
    if variant == "cubic":
        assert abs(s.slope_jump) < 1e-9
    exterior = np.linspace(s.join, 3 * rec["reference_a"], 500)
    np.testing.assert_array_equal(s(exterior), old(exterior))
    shifted = inner.Surface(_fixture(material, offset=-500), variant)
    x = np.linspace(0.0, 0.40, 333)
    np.testing.assert_allclose(s.finite(x), shifted.finite(x), atol=2e-10, rtol=0)


def test_quadratic_control_and_profile():
    rec = _fixture()
    old = nonlinear.Surface(rec)
    s = inner.Surface(rec, "quadratic")
    r = np.geomspace(1e-8, 6, 1000)
    np.testing.assert_array_equal(s(r), old(r))
    x = np.linspace(0, 0.20, 1000)
    np.testing.assert_allclose(s.finite(x), old.w0 + old.g0 * (0.2 / 2) * ((x / 0.2) ** 2 - 1))
    rows = list(inner.points(rec))
    assert len(rows) == len(inner.RADII)
    assert rows[0]["r_a"] == 0 and rows[0]["direct_ev"] is None
    assert math.isfinite(rows[0]["difference_ev"])
    assert rows[0]["direct_finite_ev"] == pytest.approx(inner.Surface(rec).finite(0))
    assert all(row["difference_ev"] == pytest.approx(0) for row in rows if row["r_a"] >= 0.2)
    mid = next(row for row in rows if row["r_a"] == 0.10)
    assert mid["direct_ev"] - mid["quadratic_ev"] == pytest.approx(mid["difference_ev"])


def test_reject_unmatched_or_invalid_data():
    rec = _fixture()
    with pytest.raises(ValueError):
        inner.Surface(rec, "molecule")
    s = inner.Surface(rec)
    for r in (0.0, -1.0, np.nan, np.inf):
        with pytest.raises(ValueError):
            s(r)
    for field, value in (
        ("strain", 0.02),
        ("pair", [5, 4]),
        ("reference_a", 2),
        ("material", "ZrD2"),
    ):
        rec = _fixture()
        rec["inner"][field] = value
        with pytest.raises(ValueError, match="different cells"):
            inner.Surface(rec)
    for field, value in (("finite_ha", np.nan), ("r_a", 0.2001), ("converged", False)):
        rec = _fixture()
        rec["inner"]["points"][5][field] = value
        with pytest.raises(ValueError):
            inner.Surface(rec)
    rec = _fixture()
    rec["inner"]["points"][0]["finite_ha"] = 1.0
    with pytest.raises(ValueError, match="limit"):
        inner.Surface(rec)
    del rec["inner"]["points"][0]
    with pytest.raises(ValueError, match="knots"):
        inner.Surface(rec)


def test_energy_archive_guard():
    task = _task()
    for field in (
        "electronic_free_ha",
        "regular_ion_ha",
        "finite_ha",
        "residual_ha",
        "electrons",
        "entropy_kb",
    ):
        data = _fixture()["inner"]
        data["points"][5][field] += 1.0
        with pytest.raises(ValueError, match="inconsistent"):
            inner._check_energies(data, task)
    data = _fixture()["inner"]
    data["kpoint"] = "offset"
    with pytest.raises(ValueError, match="settings"):
        inner._check_energies(data, task)


def test_mesh_choice_ignores_gain():
    subset = [
        dict(material="PdD", bond="4-5", strain=s, mesh=m, log10_gain=-m)
        for s, m in [(0, 2), (0, 4), (0.02, 2)]
    ]
    assert inner._preferred(subset) == subset[1:]


def test_command_replay(tmp_path, monkeypatch, capsys):
    task, rec = _task(), _fixture()
    (tmp_path / "periodic").mkdir()
    (tmp_path / "periodic" / (task[2] + ".json")).write_text(json.dumps(rec["inner"]))
    loaded = inner.load_path(tmp_path, OUTER, task, verify=True)
    assert loaded == rec
    monkeypatch.setattr(approach, "datasets", lambda: iter([task]))
    out = tmp_path / "replay"
    inner.main(["--source", str(tmp_path), "--outer", str(OUTER), "--out", str(out)])
    s = json.loads((out / "summary.json").read_text())
    assert json.loads(capsys.readouterr().out) == s
    assert s["all_new"]["count"] == 12
    assert s["all_rows"]["count"] == 16
    assert s["thermal_rows"] == 8
    assert s["max_quadrature_error_e"] == pytest.approx(0.01)
    assert s["max_inner_residual_ha"] == pytest.approx(1e-8)
    assert s["electronic_points"] == len(inner.RADII)
    rows = _read(out / "driven.csv")
    previous = {
        r["phase_deg"]: float(r["log10_gain"])
        for r in _read(OUTER / "driven.csv")
        if r["material"] == "TiD2" and r["strain"] == "0.0" and r["variant"] == "direct"
    }
    assert len(previous) == 4
    for d in rows:
        lg = float(d["log10_gain"])
        assert lg == pytest.approx(
            float(d["log10_events"]) + math.log10(3.65e6 / float(d["input_ev"]))
        )
        assert lg - previous[d["phase_deg"]] == pytest.approx(
            float(d["log10_gain_change"]), abs=5e-6
        )
        if d["variant"] == "quadratic":
            assert float(d["log10_gain_change"]) == 0
    direct = [d for d in rows if d["variant"] == "direct"]
    assert _read(out / "leaders.csv") == [max(direct, key=lambda r: float(r["log10_gain"]))]
    checks = {r["variant"]: r for r in _read(out / "barrier.csv")}
    assert set(checks) == set(inner.VARIANTS)
    for check in checks.values():
        assert 0 < float(check["below_020_fraction"]) < 1
    assert checks["direct"]["below_020_decades"] != checks["quadratic"]["below_020_decades"]
    with pytest.raises(ValueError, match="incomplete"):
        inner.aggregate([rec], [], [], [], out)


def test_installed_command(tmp_path, monkeypatch, capsys):
    from cf import cli

    with pytest.raises(SystemExit):
        cli.main(["inner", "--outer", str(tmp_path), "--out", str(tmp_path)])
    task = _task()
    monkeypatch.setattr(approach, "datasets", lambda: iter([task]))
    cli.main(
        [
            "inner",
            "--source",
            str(OUTER.parent / "inner"),
            "--out",
            str(tmp_path),
            "--verify",
            "--plot",
        ]
    )
    assert json.loads(capsys.readouterr().out)["electronic_points"] == 17
    for name in ["gains", "potential"]:
        assert (tmp_path / f"{name}.png").read_bytes().startswith(b"\x89PNG")
