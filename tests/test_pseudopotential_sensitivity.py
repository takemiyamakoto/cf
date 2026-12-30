"""Check the published pseudopotential scale on the leading path."""

import csv
import importlib.util
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "sensitivity", ROOT / "examples/pseudopotential_sensitivity.py"
)
study = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(study)
DATA = ROOT / "results/refined"


def _read(name):
    with (DATA / name).open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def test_shift_changes_only_short_separations():
    record = dict(
        points=[dict(r_a=r, delta_ev=1.0, gradient_ev_a=-2.0) for r in (0.2, 0.6, 1.5, 2.8)]
    )
    moved = study.shifted(
        record, study.hydrogen_check.correction(ROOT / "results/nonlinear/molecule")
    )["points"]
    assert moved[0]["delta_ev"] == pytest.approx(1 - 0.785, abs=1e-3)
    assert moved[2:] == record["points"][2:]
    assert record["points"][0]["delta_ev"] == 1.0


def test_published_scale(monkeypatch):
    monkeypatch.chdir(ROOT)
    rows = {r["path"]: r for r in _read("pseudopotential.csv")}
    latest = {r["path"]: r["current"] for r in _read("paths.csv") if r["axis"] == "outer"}
    assert {name: r["mesh"] for name, r in rows.items()} == latest and len(rows) == 39
    leader = max(
        (r for r in _read("leaders.csv") if r["selection"] == "latest"),
        key=lambda r: float(r["gain"]),
    )
    expected = rows[leader["path"]]
    assert float(expected["gain"]) == pytest.approx(float(leader["gain"]), rel=1e-9)
    [fresh] = study.run(DATA, ROOT / "results/nonlinear/molecule", names={leader["path"]})
    for field in ("gain", "shifted_gain", "gain_ratio", "min_rate_ratio", "max_rate_ratio"):
        assert fresh[field] == pytest.approx(float(expected[field]), rel=1e-9)
