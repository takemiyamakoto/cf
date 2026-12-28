"""Check the full published grid without a DFT executable or network access."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

from cf import qe, screening

DATA = Path(__file__).resolve().parents[1] / "results" / "screened"


def read_csv(name):
    with (DATA / name).open(newline="", encoding="utf8") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return row["dataset"], row["material"], float(row["strain"])


def test_all_electronic_inputs():
    records = {key(r): r for r in read_csv("response.csv")}
    assert len(records) == 36
    for label, c, s in screening.datasets():
        folder = DATA / label / qe.name(c, s)
        bands = json.loads((folder / "bands.json").read_text())
        assert bands["scf_error_ha"] < 5e-8
        assert bands["pseudopotentials"] == {
            qe.upf(el): qe.DIGESTS[el] for el in set(bands["symbols"])
        }
        qe.check_geometry(bands, c.strained(s))
        electronic = screening.band_report(bands)
        r = records[label, c.name, s]
        for prop in ["dos_ev", "bulk_a", "frozen_010_a", "frozen_030_a", "kf_inv_a"]:
            assert float(r[prop]) == pytest.approx(electronic[prop], rel=1e-6)
        assert int(r["mesh"]) == bands["mesh"][0]
        assert float(r["localfield_a"]) >= float(r["bulk_a"])
        assert float(r["cg_residual"]) < 2e-10
        assert float(r["ldos_integral_relerr"]) < 2e-4
        with np.load(folder / "field.npz", allow_pickle=False) as arrays:
            temp = arrays["ldos_ev_a3"]
            assert temp.ndim == 3 and np.isfinite(temp).all()
            assert temp.mean(dtype=float) == pytest.approx(electronic["dos_ev_a3"], rel=2e-4)


def test_all_energy_budgets_and_selection():
    records = {key(r): r for r in read_csv("response.csv")}
    trials = read_csv("driven.csv")
    thermal = read_csv("thermal.csv")
    assert len(trials) == 720
    assert len(thermal) == 360
    assert len({(*key(r), r["phase_deg"], r["method"]) for r in trials}) == 720
    assert len({(*key(r), r["temperature_k"], r["method"]) for r in thermal}) == 360
    for r in trials + thermal:
        assert float(r["screening_a"]) == float(records[key(r)][screening.METHODS[r["method"]]])
    for r in trials:
        assert float(r["input_ev"]) > 0
        work = float(r["net_work_ev"])
        assert work == pytest.approx(float(r["heat_ev"]) + float(r["residual_ev"]), abs=1e-12)
        assert 0 < work <= float(r["positive_work_ev"]) + 1e-12
        q_log = float(r["log10_events"]) + math.log10(3.65e6 / float(r["input_ev"]))
        assert q_log == pytest.approx(float(r["log10_gain"]), abs=1e-10)
        assert q_log < float(r["log10_subspace_gain_bound"]) < 0
    report = json.loads((DATA / "summary.json").read_text())
    selected = screening.highest_resolution(trials)
    assert len(selected) == 600
    for method, result in report["finest_by_method"].items():
        group = [r for r in selected if r["method"] == method]
        assert len(group) == result["count"] == 120
        assert max(float(r["log10_gain"]) for r in group) == result["best"]["log10_gain"]
        assert max(
            float(r["log10_gain"]) + math.log10(float(r["input_ev"]) / float(r["net_work_ev"]))
            for r in group
        ) == pytest.approx(result["max_log10_ideal_recovery"])


def test_grid_refinement():
    data = read_csv("refinement.csv")
    assert len(data) == 16
    for row in data:
        if int(row["levels"]) != 64:
            continue
        before = next(
            r
            for r in data
            if r["material"] == row["material"]
            and r["phase_deg"] == row["phase_deg"]
            and r["levels"] == "40"
        )
        assert abs(float(before["log10_gain"]) - float(row["log10_gain"])) < 0.01
