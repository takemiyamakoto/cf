"""Check domain matching, model choices and bookkeeping of the screening sweep."""

import csv
import json
from pathlib import Path

import pytest

from cf import qe, screening, study
from cf.screen_figure import render

ARCHIVE = Path(__file__).resolve().parents[1] / "results" / "screened"


def test_design():
    design = list(screening.datasets())
    assert len(design) == 36
    assert len({(label, c.name, s) for label, c, s in design}) == 36
    assert len({c.name for label, c, s in design if label == "electronic"}) == 10
    for c in study.structure_set(study.Plan()):
        assert {s for label, m, s in design if label == "electronic" and c.name == m.name} == {
            0.0,
            -0.02,
            0.02,
        }


def test_rerun_from_archived_bands(tmp_path, monkeypatch):
    # One complete case exercises all three interaction models and both smearing controls.
    monkeypatch.setattr(
        screening, "datasets", lambda: [("electronic", study.structure_set(study.Plan())[0], 0.0)]
    )
    summary = screening.rerun(ARCHIVE, tmp_path)
    assert summary["electronic_cases"] == 1
    assert summary["thermal_rows"] == 10
    assert summary["all_driven_including_checks"]["count"] == 20
    assert summary["all_driven_including_checks"]["parity_count"] == 0
    response = next(csv.DictReader((tmp_path / "response.csv").read_text().splitlines()))
    assert float(response["bulk_a"]) == pytest.approx(0.35742, abs=1.0e-5)
    assert float(response["localfield_a"]) == pytest.approx(0.4983, abs=1.0e-4)
    assert float(response["cg_residual"]) < 2e-10
    assert float(response["ldos_integral_relerr"]) < 1.0e-5
    winners = summary["main_by_method"]
    assert winners["bulk"]["best"]["log10_gain"] == pytest.approx(-101.32, abs=0.01)
    assert winners["lindhard"]["best"]["log10_gain"] == pytest.approx(-104.99, abs=0.01)
    assert winners["periodic_ldos"]["best"]["log10_gain"] == pytest.approx(-113.90, abs=0.01)
    with (tmp_path / "leaders.csv").open() as f:
        assert len(list(csv.DictReader(f))) == 5
    assert render(tmp_path).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_bad_electronic_data(tmp_path):
    c = study.structure_set(study.Plan())[0]
    d = tmp_path / qe.name(c, 0.0)
    d.mkdir()
    (d / "bands.json").write_text(json.dumps({"material": "other", "strain": 0}))
    with pytest.raises(ValueError, match="mismatched"):
        screening.evaluate(tmp_path, c, 0.0)


def test_best_separates_methods_and_meshes():
    rows = [
        dict(dataset=label, material="PdD", method=method, log10_gain=q)
        for label in ("fine", "electronic")
        for method in ("bulk", "lindhard")
        for q in (-100, -85, -90)
    ]
    selected = screening.best_per_crystal(rows)
    assert len(selected) == 4
    assert all(s["log10_gain"] == -85 for s in selected)


def test_best_available_grid_is_independent_of_yield():
    rows = [
        dict(material="PdD", strain=s, mesh=n, log10_gain=-n)
        for s, n in [(0, 6), (0, 14), (-0.02, 6)]
    ]
    rows.extend([dict(rows[1], log10_gain=-100), dict(rows[0], material="TiD2")])
    assert screening.highest_resolution(rows) == rows[1:]
