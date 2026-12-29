"""Independent consistency checks on all published constrained-pair results."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

from cf import approach, nonlinear

ROOT = Path(__file__).resolve().parents[1] / "results" / "nonlinear"


def _read(file):
    with (ROOT / file).open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def _key(row):
    return row["material"], float(row["strain"]), row["bond"], int(row["mesh"])


def test_all_constrained_points():
    datasets = list(approach.datasets())
    assert len(datasets) == 45
    archive = _read("points.csv")
    assert len(archive) == 534
    expected = []
    for task in datasets:
        label, mesh, name, c, s, pair, multiplicity = task
        folder = ROOT / label / name
        rec, rows = nonlinear.load_path(ROOT, task, verify=True)
        expected.extend(rows)
        d0 = c.atoms.get_distance(*pair)
        assert rec["reference_a"] == pytest.approx(d0)
        surface = nonlinear.Surface(rec)
        charge = json.loads((folder / "charge.json").read_text())
        assert [r["fft"] for r in rec["points"]] == charge["native_grids"]
        with np.load(folder / "profiles.npz", allow_pickle=False) as fields:
            assert fields["distance_a"] == pytest.approx([r["r_a"] for r in rows], abs=5e-8)
            for what in ("density_e_a3", "deformation_e_a3"):
                assert fields[what].shape == (len(rows), 161)
                assert np.isfinite(fields[what]).all()
        for row in rows:
            assert surface(row["r_a"]) == pytest.approx(row["delta_ev"], abs=5.1e-4)
            assert row["scf_error_ha"] < 5e-8
            assert abs(row["sphere_redistributed_e"]) <= row["redistributed_e"] + 1e-3
            assert abs(row["sphere_nonlinear_e"]) <= row["nonlinear_e"] + 1e-3
        assert rows[0]["delta_ev"] == rows[0]["redistributed_e"] == 0
    for a, b in zip(archive, expected, strict=True):
        assert _key(a) == _key(b)
        for k, v in b.items():
            if isinstance(v, str):
                assert a[k] == v
            else:
                assert float(a[k]) == pytest.approx(v, abs=1e-10, rel=1e-9)


def test_all_nuclear_budgets():
    driven = _read("driven.csv")
    thermal = _read("thermal.csv")
    summary = json.loads((ROOT / "summary.json").read_text())
    variants = set(nonlinear.VARIANTS)
    assert len(driven) == len({(_key(r), r["variant"], r["phase_deg"]) for r in driven}) == 1080
    assert (
        len(thermal) == len({(_key(r), r["variant"], r["temperature_k"]) for r in thermal}) == 540
    )
    assert {r["variant"] for r in driven} == variants
    by_key = {(_key(r), r["variant"]): r for r in thermal if float(r["temperature_k"]) == 300.0}
    for r in driven:
        assert float(r["duration_fs"]) / (10 * int(r["steps"])) <= 10.0
        base = by_key[_key(r), r["variant"]]
        thermal_events = float(base["log10_rate_s"]) + math.log10(float(r["duration_fs"]) * 1e-15)
        assert thermal_events == pytest.approx(float(r["log10_thermal_events"]), abs=1e-9)
        ratio_log = float(r["log10_events"]) + math.log10(3.65e6 / float(r["positive_work_ev"]))
        assert ratio_log == pytest.approx(float(r["log10_gain"]), abs=1e-9)
        assert ratio_log < float(r["log10_subspace_gain_bound"]) < 0
        gain = 10.0**ratio_log
        inc = gain * (-math.expm1(math.log(10) * (thermal_events - float(r["log10_events"]))))
        assert np.sign(inc) == int(r["increment_sign"])
        if inc:
            assert math.log10(abs(inc)) == pytest.approx(
                float(r["log10_abs_incremental_gain"]), abs=1e-6
            )
        assert 0 < float(r["net_work_ev"]) <= float(r["positive_work_ev"]) + 1e-12
        assert float(r["net_work_ev"]) == pytest.approx(
            float(r["residual_ev"]) + float(r["heat_ev"]), abs=1e-11
        )
        assert float(r["final_trace_error"]) < 1e-9
        assert float(r["min_final_eigenvalue"]) > -1e-12
    assert max(float(r["log10_gain"]) for r in driven) == summary["all_rows"]["best"]["log10_gain"]
    assert summary["all_rows"]["parity_count"] == 0
    assert summary["electronic_points"] == 534


def test_finest_mesh_and_refinements():
    rows = _read("driven.csv")
    leaders = _read("leaders.csv")
    mesh = {
        k: max(int(r["mesh"]) for r in rows if _key(r)[:3] == k)
        for k in {_key(r)[:3] for r in rows}
    }
    assert len(mesh) == 39
    selected = [r for r in rows if _key(r)[-1] == mesh[_key(r)[:3]] and r["variant"] == "direct"]
    assert len(selected) == 156
    assert len(leaders) == len({r["material"] for r in leaders}) == 10
    for r in leaders:
        assert r in selected
        assert float(r["log10_gain"]) == max(
            float(s["log10_gain"]) for s in selected if s["material"] == r["material"]
        )
    refinement = _read("refinement.csv")
    coarse = {(_key(r), r["phase_deg"]): r for r in refinement if r["levels"] == "40"}
    fine = {(_key(r), r["phase_deg"]): r for r in refinement if r["levels"] == "64"}
    assert set(coarse) == set(fine) and len(fine) >= 32
    for key, row in fine.items():
        assert coarse[key] in rows
        assert float(row["log10_gain"]) < 0
        assert abs(float(row["log10_gain"]) - float(coarse[key]["log10_gain"])) < 0.05


def test_action_fraction():
    rows = _read("barrier.csv")
    assert len(rows) == 45
    for r in rows:
        assert 0.2 < float(r["inner_turn_a"]) < float(r["reference_a"]) + 0.36
        assert float(r["below_020_fraction"]) == pytest.approx(
            float(r["below_020_decades"]) / float(r["ground_action_decades"])
        )
        assert 0 < float(r["below_020_fraction"]) < 1
        assert 0 < float(r["delta_020_ev"]) < float(r["bare_020_ev"])
