"""Independent checks of the cutoff estimate and the archive join."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from cf import approach, dynamics, inner, nonlinear, pair
from cf import window_bound as window

RESULTS = Path(__file__).resolve().parents[1] / "results"
SOURCE = RESULTS / "nuclear"


def _read(filename):
    with filename.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


@pytest.mark.parametrize("power", [1, 2, 7, 40])
def test_cutoff_norms_for_convex_radial_functions(power):
    # Each test function has u(X)=1 and is convex from the origin through X.
    R, X = 0.0005, 0.003
    endpoint, commutator = window.norm_factors(R, X)

    def density(r):
        z = np.clip((r - R) / R, 0, 1)
        chi = z**2 * (3 - 2 * z)
        return ((1 - chi) * (r / X) ** power) ** 2

    def defect(r):
        z = (r - R) / R
        d1 = 6 * z * (1 - z) / R
        d2 = 6 * (1 - 2 * z) / R**2
        return (pair._KINETIC * (r / X) ** power * (d2 + 2 * power * d1 / r)) ** 2

    assert math.sqrt(quad(density, 0, 2 * R, points=[R])[0]) <= endpoint
    assert math.sqrt(quad(defect, R, 2 * R)[0]) <= commutator


def test_estimate_separates_norms_before_squaring():
    reference = window.estimate(-52.0, 120, 500, 0.003)
    end = 10 ** reference["log10_endpoints"]
    propagation = 10 ** reference["log10_propagation"]
    probability = (end + propagation) ** 2
    assert reference["log10_probability_bound"] == pytest.approx(math.log10(probability))
    assert reference["log10_window_bound"] == pytest.approx(math.log10(probability * 4.1e6 / 0.003))
    # Doubling the number of intervals doubles the endpoint term only.
    twice = window.estimate(-52.0, 240, 500, 0.003)
    assert twice["log10_endpoints"] - reference["log10_endpoints"] == pytest.approx(math.log10(2))
    assert twice["log10_propagation"] == reference["log10_propagation"]
    assert window.estimate(1.0, 1, 10.0, 0.003)["log10_probability_bound"] == 0
    assert math.isfinite(window.estimate(-900, 1, 10, 0.003)["log10_window_bound"])
    for bad in [(0, 1), (1, 2), (1, np.inf)]:
        with pytest.raises(ValueError):
            window.norm_factors(*bad)
    for bad in [(math.nan, 1, 1, 1), (-5, 0, 1, 1), (-5, 1, -1, 1), (-5, 1, 1, 0)]:
        with pytest.raises(ValueError):
            window.estimate(*bad)


def test_archive_and_budget():
    archive = _read(SOURCE / "window_bound.csv")
    reference = {
        (name, i): row
        for name in ("driven", "refinement")
        for i, row in enumerate(_read(SOURCE / (name + ".csv")), 1)
    }
    assert len(archive) == len(reference) == 760
    for row in archive:
        run = reference.pop((row["dataset"], int(row["row_id"])))
        assert all(run[key] == row[key] for key in set(run) & set(row))
        assert float(row["barrier_margin_ev"]) > 0
        segments = 20 * int(run["steps"])
        assert int(row["segments"]) == segments
        r, x = float(row["radius_fm"]) * 1e-5, float(row["sample_fm"]) * 1e-5
        u = 10 ** float(row["log10_tail_norm"])
        amplitude = u * (2 * r / x)
        derivative = u / (x - 2 * r)
        endpoint = math.sqrt(2 * r) * amplitude
        error = pair._KINETIC * math.sqrt(r) * (6 * amplitude / r**2 + 3 * derivative / r)
        probability = min(
            1, (2 * segments * endpoint + float(run["duration_fs"]) * error / dynamics.HBAR) ** 2
        )
        assert float(row["log10_probability_bound"]) == pytest.approx(
            math.log10(probability), abs=1e-11
        )
        gain = probability * 4.1e6 / float(run["positive_work_ev"])
        assert float(row["log10_window_bound"]) == pytest.approx(math.log10(gain), abs=1e-11)
    assert not reference


def test_cli_rebuild_one_pair_without_nuclear_rates(tmp_path, monkeypatch, capsys):
    task = next(approach.datasets())
    record = inner.load_path(RESULTS / "inner", RESULTS / "nonlinear", task)
    monkeypatch.setattr(approach, "datasets", lambda: iter([task]))
    rows = _read(SOURCE / "driven.csv")
    selected = [
        row
        for row in rows
        if (row["material"], float(row["strain"]), row["bond"], int(row["mesh"]))
        == nonlinear._label(record)
    ]
    assert len(selected) == 16
    with (tmp_path / "driven.csv").open("w", newline="", encoding="utf8") as out:
        columns = [k for k in selected[0] if not k.startswith("log10_")]
        writer = csv.DictWriter(out, columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(selected)
    window.main(
        [
            "--source",
            str(tmp_path),
            "--inner-root",
            str(RESULTS / "inner"),
            "--outer-root",
            str(RESULTS / "nonlinear"),
            "--out",
            str(tmp_path),
        ]
    )
    assert json.loads(capsys.readouterr().out)["count"] == len(selected)
    archived = _read(SOURCE / "window_bound.csv")
    for row, expected in zip(_read(tmp_path / "window_bound.csv"), archived[:16], strict=True):
        assert float(row["log10_window_bound"]) == pytest.approx(
            float(expected["log10_window_bound"]), abs=2e-5
        )
