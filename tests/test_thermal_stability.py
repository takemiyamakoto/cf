"""Recreate a thermal spectrum and check every independent channel in the window test."""

import csv
import math
from itertools import islice
from pathlib import Path

import numpy as np
import pytest

from cf import coupled, dynamics, study
from cf import thermal_stability as ts

FIXED = Path(__file__).resolve().parents[1] / "results/coupled/fixed"


def _example(tmp_path):
    for filename, count in [("levels.csv", 40), ("thermal.csv", 2)]:
        with (FIXED / filename).open() as f:
            rows = [
                r for r in islice((r for r in csv.DictReader(f) if r["variant"] == "direct"), count)
            ]
        study.save_csv(tmp_path / filename, rows)
    return ts._spectra(tmp_path)


def test_six_rates_and_two_temperatures(tmp_path):
    paths = _example(tmp_path)
    reference = ts._reference(tmp_path, paths)
    file = FIXED / "scattering/primary.npz"
    rows = ts._variations(tmp_path, paths, reference, [file])
    levels = ts._read(tmp_path / "levels.csv")
    e = np.array([float(r["e_ev"]) for r in levels])
    for row in rows:
        p = dynamics.gibbs(e, row["temperature_k"])
        rates = np.array([[10 ** float(r[k]) for k in ts.LOGS[:6]] for r in levels])
        expected = p @ rates
        all_rates = [*expected, expected[::2].sum(), expected[1::2].sum(), expected.sum()]
        np.testing.assert_allclose(
            [row[k] for k in ts.LOGS], np.log10(all_rates), atol=1e-9, rtol=0
        )
    next(iter(reference.values()))["log10_n_s"] = 0
    with pytest.raises(ArithmeticError, match="primary rate mismatch"):
        ts._variations(tmp_path, paths, reference, [file])


def test_reject_unequal_surface_and_bad_grid(tmp_path):
    paths = _example(tmp_path)
    pair = coupled.load(FIXED / "scattering/primary.npz")
    pair[1].radius = 32.0
    with pytest.raises(ValueError, match="40 fm"):
        ts._rates(pair, list(paths.values()))
    rows = ts._read(tmp_path / "levels.csv")
    rows[3]["ln_j2_P"] = 42.0
    study.save_csv(tmp_path / "levels.csv", rows)
    with pytest.raises(ValueError, match="common"):
        ts._spectra(tmp_path)
    study.save_csv(tmp_path / "levels.csv", rows[1:])
    with pytest.raises(ValueError, match="complete"):
        ts._spectra(tmp_path)


@pytest.mark.parametrize("field", ts.LOGS)
def test_every_partial_and_branch_must_pass(field):
    cases = ["aa", "start", "bb", "mid", "primary"]
    rows = []
    for i, case in enumerate(cases):
        for temp in ts.TEMPERATURES:
            row = dict.fromkeys(ts.KEY, 1)
            row.update(temperature_k=temp, case=case)
            row.update(dict.fromkeys(ts.LOGS, -110.0))
            if temp == 300 and i == 0:
                row[field] -= math.log10(1.01)
            rows.append(row)
    steps = list(ts._steps(rows, {"compact": list(enumerate(cases))}))
    assert [s["status"] for s in steps] == ["insufficient", "insufficient", "unstable", "stable"]
    assert steps[0]["max_change_pct"] == pytest.approx(1.0)
    assert not steps[0]["step_below_one_percent"]
    assert steps[-1]["window_max_change_pct"] == 0
