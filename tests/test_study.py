"""Cross-check scan output, passive controls, paired design and refinement."""

import csv
import json
import math

import pytest
from scipy.constants import eV

from cf import audit, study


@pytest.mark.parametrize(
    "settings",
    [
        {"materials": ("PdD", "PdD")},
        {"screening_a": ()},
        {"strains": (-1,)},
        {"temperatures_k": (100,)},
        {"phases_deg": (math.nan,)},
        {"couplings": (0,)},
        {"efficiency": 1.01},
        {"overhead_ev": -0.1},
    ],
)
def test_invalid_scan(settings):
    with pytest.raises(ValueError):
        study.Plan(**settings)


@pytest.mark.parametrize("change", [-400, -1, -1e-10, 0, 1e-10, 1, 400])
def test_signed_increment_in_log_space(change):
    # The passive hazard and even the higher driven hazard underflow in linear space.
    summary = {"log10_events": -1000 + change, "log10_gain": -991 + change}
    result = study.incremental(summary, -1000)
    assert result["increment_sign"] == (change > 0) - (change < 0)
    assert result["log10_rate_boost"] == pytest.approx(change, abs=1e-12)
    if change == 0:
        assert result["log10_abs_incremental_gain"] is None
        return
    if abs(change) > 300:
        expected = -991 + max(0, change)
    elif abs(change) == 1:
        expected = -991 + math.log10(abs(10**change - 1))
    else:
        # Linearize 10**x using the actual representable log difference.
        expected = -991 + math.log10(abs(summary["log10_events"] + 1000) * math.log(10))
    assert result["log10_abs_incremental_gain"] == pytest.approx(expected, abs=1e-9)


def test_no_budget_has_no_incremental_gain():
    r = study.incremental({"log10_events": -42, "log10_gain": None}, -43)
    assert r["increment_sign"] == 1
    assert r["log10_abs_incremental_gain"] is None


@pytest.fixture(scope="module")
def tiny_scan(tmp_path_factory):
    out = tmp_path_factory.mktemp("scan")
    plan = study.Plan(
        materials=("PdD",),
        vacancies=False,
        strains=(0.0,),
        screening_a=(0.4,),
        temperatures_k=(0.0, 300.0),
        phases_deg=(0.0, 180.0),
        cutoff_a=3.2,
        levels=8,
        dx_a=0.004,
        steps_per_cycle=16,
        efficiency=0.6,
        overhead_ev=0.001,
    )
    study.scan(plan, out)
    return out, json.loads((out / "summary.json").read_text())


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def test_one_shell_baseline_and_energy_units(tiny_scan):
    out, summary = tiny_scan
    assert summary["n_structures"] == summary["cases"] == 1
    thermal = read_rows(out / "thermal.csv")
    driven = read_rows(out / "driven.csv")
    assert len(thermal) == summary["thermal_rows"] == 2
    assert len(driven) == summary["driven_rows"] == 2
    assert float(thermal[0]["edge_contact_fraction"]) == 0
    assert [float(r["phase_deg"]) for r in driven] == [0, 180]
    assert all(float(r["temperature_k"]) == 300 for r in driven)
    warm = thermal[-1]
    # The FCC D sublattice has four sites, twelve neighbours and two ends per pair.
    assert int(warm["shells"]) == 1
    assert float(warm["pairs_cell"]) == 24
    pairs_cm3 = 24 / (4.084e-8) ** 3
    per_pair_rate = float(warm["log10_rate_s_cm3"]) - math.log10(pairs_cm3)
    assert float(warm["log10_power_w_cm3"]) == pytest.approx(
        float(warm["log10_rate_s_cm3"]) + math.log10(3.65e6 * eV), abs=1e-11
    )
    for row in driven:
        r = {k: float(v) for k, v in row.items() if k != "material" and v}
        passive = per_pair_rate + math.log10(r["duration_fs"] * 1e-15)
        assert r["log10_thermal_events"] == pytest.approx(passive, abs=1e-11)
        assert r["log10_rate_boost"] == pytest.approx(r["log10_events"] - passive, abs=1e-11)
        assert r["input_ev"] == pytest.approx(r["positive_work_ev"] / 0.6 + 0.001)
        assert r["log10_gain"] == pytest.approx(
            r["log10_events"] + math.log10(3.65e6 / r["input_ev"]), abs=1e-10
        )
        assert r["log10_gain"] <= r["log10_subspace_gain_bound"]
        assert r["interference_factor"] == pytest.approx(
            10 ** (r["log10_events"] - r["log10_diagonal_events"])
        )
    assert summary["best_model_gain"]["log10_gain"] == max(float(r["log10_gain"]) for r in driven)
    positive = [
        float(r["log10_abs_incremental_gain"]) for r in driven if int(r["increment_sign"]) > 0
    ]
    assert summary["best_incremental_gain"]["log10_abs_incremental_gain"] == max(positive)
    assert summary["model_cases_at_or_above_parity"] == 0


def test_paired_sensitivity_design_and_controls(tiny_scan):
    _, summary = tiny_scan
    cases = list(audit._inputs(summary, exponent=2))
    assert cases == list(audit._inputs(summary, exponent=2))
    ref, radial, basis, time, joint = cases[:5]
    assert radial["dx_a"] == joint["dx_a"] == ref["dx_a"] / 2
    assert basis["levels"] == joint["levels"] > ref["levels"]
    assert joint["steps_per_cycle"] == 2 * time["steps_per_cycle"] == 4 * ref["steps_per_cycle"]
    phases = [r for r in cases if r["label"] == "phase"]
    assert [r["phase_deg"] for r in phases] == [i * 22.5 for i in range(16)]
    assert all(p == dict(ref, label="phase", phase_deg=p["phase_deg"]) for p in phases)
    samples = [r for r in cases if r["label"] == "sensitivity"]
    assert len(samples) == 8
    for pd, ti in zip(samples[:4], samples[4:], strict=True):
        assert (pd["material"], ti["material"]) == ("PdD", "TiD2")
        assert pd["distance_a"] == pytest.approx((1 + pd["strain"]) * 4.084 / math.sqrt(2))
        assert ti["distance_a"] == pytest.approx((1 + ti["strain"]) * 2.22)
        assert pd["quantum_mev"] / 37 == pytest.approx(ti["quantum_mev"] / 100.45)
        for key, (lo, hi) in audit.RANGES.items():
            if key == "quantum_scale":
                assert lo <= pd["quantum_mev"] / 37 <= hi
            else:
                assert lo <= pd[key] == ti[key] <= hi
    replay = audit._evaluate(ref)
    for key in ("log10_events", "log10_gain", "input_ev", "interference_factor"):
        assert replay[key] == pytest.approx(summary["best_model_gain"][key], abs=1e-11)
