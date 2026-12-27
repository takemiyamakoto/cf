"""Independent arithmetic checks on the published reference files."""

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from cf.frozen import summarize

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "results" / "reference"


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_reference_grid_and_budget():
    summary = read_json("summary.json")
    inputs = (BASE / "src" / "cf" / "materials.json").read_bytes()
    assert hashlib.sha256(inputs).hexdigest() == summary["materials_sha256"]
    grid = rows("driven.csv")
    assert len(grid) == summary["driven_rows"] == 360
    assert len(rows("thermal.csv")) == summary["thermal_rows"] == 180
    assert len(rows("waves.csv")) == 2160
    keys = ("material", "strain", "screening_a", "phase_deg", "coupling")
    assert len({tuple(r[k] for k in keys) for r in grid}) == len(grid)
    for r in grid:
        q = 10 ** float(r["log10_events"]) * 3.65e6 / float(r["input_ev"])
        assert math.log10(q) == pytest.approx(float(r["log10_gain"]), abs=1e-11)
        incremental = q * (1 - 10 ** (-float(r["log10_rate_boost"])))
        assert math.copysign(1, incremental) == float(r["increment_sign"])
        assert math.log10(abs(incremental)) == pytest.approx(
            float(r["log10_abs_incremental_gain"]), abs=1e-9
        )
        assert float(r["net_work_ev"]) == pytest.approx(
            float(r["residual_ev"]) + float(r["heat_ev"]), abs=1e-15
        )
    best = max(grid, key=lambda r: float(r["log10_gain"]))
    assert float(best["log10_gain"]) == summary["best_model_gain"]["log10_gain"] < 0
    assert summary["model_cases_at_or_above_parity"] == 0


def test_reference_time_integration():
    history = rows("trace/history.csv")
    report = read_json("trace/trace.json")["metrics"]
    integrated = math.fsum(
        (float(right["time_fs"]) - float(left["time_fs"]))
        * (10 ** float(left["log10_rate_s"]) + 10 ** float(right["log10_rate_s"]))
        * 0.5e-15
        for left, right in zip(history, history[1:])
    )
    assert math.log10(integrated) == pytest.approx(report["log10_events"], abs=1e-11)
    assert report["log10_gain"] == pytest.approx(
        read_json("summary.json")["best_model_gain"]["log10_gain"], abs=1e-10
    )
    with np.load(DATA / "trace" / "wavefunctions.npz", allow_pickle=False) as data:
        dx = np.diff(data["x_a"])[0]
        u = data["u"]
        np.testing.assert_allclose(dx * (u @ u.T), np.eye(len(u)), atol=1e-8)
        rho = data["final_rho"]
        assert np.linalg.eigvalsh(rho).min() > -1e-12
        np.testing.assert_allclose(rho, rho.T.conj(), atol=1e-12)
        assert np.trace(rho) == pytest.approx(1, abs=1e-11)


def test_reference_phase_and_refinement():
    audit = read_json("audit.json")
    sample = rows("audit.csv")
    phases = [10 ** float(r["log10_events"]) for r in sample if r["label"] == "phase"]
    assert len(phases) == 16
    assert max(phases) * len(phases) / sum(phases) == pytest.approx(
        audit["peak_events_over_phase_average"]
    )
    assert len([r for r in sample if r["label"] == "sensitivity"]) == 64
    assert abs(audit["changes_joint_minus_reference"]["log10_gain"]) < 1e-4


def test_periodic_report_recalculation():
    phonon = summarize([read_json(f"phonon/point-{i}.json") for i in range(2)])
    assert phonon["quantum_mev"] == pytest.approx(
        read_json("phonon/trace/trace.json")["quantum_mev"], rel=1e-6
    )
