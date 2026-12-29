"""Reconstruct the reported changes from the archived energies and original runs."""

import csv
import json
import math
from pathlib import Path

import pytest

from cf import approach, inner, inner_checks, qe

ROOT = Path(__file__).resolve().parents[1] / "results" / "inner"
OUTER = ROOT.parent / "nonlinear"


def _read(filename, root=ROOT):
    with (root / filename).open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream))


def _key(row):
    return row["material"], float(row["strain"]), row["bond"], int(row["mesh"])


def test_crystal_potentials():
    tasks = list(approach.datasets())
    assert len(tasks) == 45
    assert len({t[2] for t in tasks}) == len(list((ROOT / "periodic").glob("*.json"))) == 39
    archive = _read("points.csv")
    assert len(archive) == 45 * 17
    for i, task in enumerate(tasks):
        rec = inner.load_path(ROOT, OUTER, task)
        samples = rec["inner"]["points"]
        anchor = next(p["finite_ha"] for p in samples if p["r_a"] == 0.2)
        assert sum(p["r_a"] < 0.2 for p in samples) == 12
        rows = archive[i * 17 : (i + 1) * 17]
        v0 = float(next(row["direct_finite_ev"] for row in rows if float(row["r_a"]) == 0.2))
        for row, p in zip(rows, samples, strict=True):
            assert _key(row) == inner._label(rec)
            assert p["residual_ha"] < 3e-7 and 0 < p["iterations"] <= 100
            r = float(row["r_a"])
            assert r == p["r_a"] and float(row["finite_ha"]) == p["finite_ha"]
            w = v0 + qe.HA_EV * (p["finite_ha"] - anchor)
            assert float(row["aligned_finite_ev"]) == pytest.approx(w, abs=1e-10)
            if r <= 0.2:
                assert float(row["direct_finite_ev"]) == pytest.approx(w, abs=1e-10)
                if r:
                    assert float(row["direct_ev"]) == pytest.approx(w + inner.C / r, rel=1e-12)
                else:
                    assert row["direct_ev"] == row["quadratic_ev"] == ""
            if r >= 0.2:
                assert float(row["difference_ev"]) == pytest.approx(0, abs=1e-10)


def test_numerical_controls():
    checks = _read("checks.csv")
    for result, row in zip(inner_checks.compare(ROOT, OUTER), checks, strict=True):
        for key, value in result.items():
            if isinstance(value, str):
                assert row[key] == value
            else:
                assert float(row[key]) == pytest.approx(value, abs=1e-10)
    reverse = [r for r in checks if r["check"] == "reverse" and 0 < float(r["r_a"]) < 0.2]
    assert len(reverse) == 18
    assert not any(float(r["r_a"]) in inner.RADII for r in reverse)
    assert max(abs(float(row["difference_ev"])) for row in reverse) < 0.003
    native = json.loads((ROOT / "checks/native.json").read_text())
    assert native["max_hamiltonian_difference_ha"] < 1e-7
    assert abs(native["native_finite_ha"] - native["batched_finite_ha"]) < 1e-9


@pytest.mark.parametrize(
    "file,variable,target,change",
    [
        ("driven.csv", "phase_deg", "log10_gain", "log10_gain_change"),
        ("thermal.csv", "temperature_k", "log10_rate_s", "log10_rate_change"),
    ],
)
def test_matched_comparisons(file, variable, target, change):
    old = {
        (_key(r), r[variable]): float(r[target])
        for r in _read(file, OUTER)
        if r["variant"] == "direct"
    }
    assert len(old) == (180 if variable == "phase_deg" else 90)
    rows = _read(file)
    expected = {(k, v) for k in old for v in inner.VARIANTS}
    keys = [((_key(r), r[variable]), r["variant"]) for r in rows]
    assert len(rows) == len(expected) and set(keys) == expected
    for row, (case, variant) in zip(rows, keys, strict=True):
        delta = float(row[target]) - old[case]
        assert float(row[change]) == pytest.approx(delta, abs=1e-8)
        if variant == "quadratic":
            assert abs(delta) < 1e-8


def test_energy_budget_and_leaders():
    summary = json.loads((ROOT / "summary.json").read_text())
    rows = _read("driven.csv")
    refined = _read("refinement.csv")
    assert len(refined) == 2 * summary["refinement"]["pairs"]
    for row in rows + refined:
        expected = float(row["log10_events"]) + math.log10(3.65e6 / float(row["positive_work_ev"]))
        assert float(row["log10_gain"]) == pytest.approx(expected, abs=1e-9)
        assert 0 < float(row["net_work_ev"]) <= float(row["positive_work_ev"]) + 1e-12
        assert float(row["net_work_ev"]) == pytest.approx(
            float(row["residual_ev"]) + float(row["heat_ev"]), abs=1e-11
        )
    direct = [r for r in rows if r["variant"] == "direct"]
    mesh = {}
    for r in direct:
        key = _key(r)[:3]
        mesh[key] = max(mesh.get(key, 0), int(r["mesh"]))
    preferred = [r for r in direct if int(r["mesh"]) == mesh[_key(r)[:3]]]
    leaders = _read("leaders.csv")
    assert len(leaders) == len({r["material"] for r in leaders}) == 10
    for leader in leaders:
        group = [r for r in preferred if r["material"] == leader["material"]]
        assert leader == max(group, key=lambda r: float(r["log10_gain"]))
    assert float(leaders[0]["log10_gain"]) == summary["variants"]["direct"]["best"]["log10_gain"]
    assert summary["all_new"]["parity_count"] == sum(
        r["variant"] != "quadratic" and float(r["log10_gain"]) >= 0 for r in rows
    )
