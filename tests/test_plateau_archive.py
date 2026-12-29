"""Cross-check all nuclear solutions, fixed-setting scans, and pulse budgets."""

import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest
from test_continuum_archive import (
    check_coherent_events_from_fresh_trajectory,
    check_stability_archive,
    check_thermal_sums_and_variations,
    check_window_budgets_driven_events_and_gains,
    rows,
)
from test_paired_archive import check_multiprecision_readout

from cf import coupled, coupled_study, plateau_report, plateau_study, surface_transport
from cf import four_body as fb
from cf.resolved_compare import LIMIT_PCT
from cf.tensor_replay import CHANNELS
from cf.thermal_stability import KEY, RATES

ROOT = Path(__file__).resolve().parents[1] / "results/plateau"
DATA = ROOT / "expanded"
SCATTERING = DATA / "scattering"


def test_thermal_totals_and_variations():
    check_thermal_sums_and_variations(DATA)


def test_drive_budgets_events_and_gains():
    check_window_budgets_driven_events_and_gains(DATA)


def test_independently_rebuilt_coherent_trajectory():
    check_coherent_events_from_fresh_trajectory(DATA)


def test_total_and_spin_variation_tables():
    check_stability_archive(DATA)


def test_multiprecision_readout():
    check_multiprecision_readout(DATA)
    assert max(float(r["max_partial_relative"]) for r in rows(DATA / "precision_audit.csv")) < 1e-9


def test_all_spin_dimensions_and_six_threshold_currents():
    cases, seq = plateau_study.schedule()
    assert {p.stem for p in SCATTERING.glob("*.npz")} == cases.keys()
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    table = rows(SCATTERING / "convergence.csv")
    assert [r["case"] for r in table] == list(cases)
    for row in table:
        case = cases[row["case"]]
        assert list(map(int, row["open_indices"].split())) == case.open_ids
        waves = []
        for j, r in zip((0, 2), coupled.load(SCATTERING / (case.name + ".npz")), strict=True):
            assert r.radius == 40 and r.J == j
            np.testing.assert_array_equal(r.release, [float(row[k]) for k in ("qp_mev", "qn_mev")])
            excited = case.nd * (2 * case.nd + 1) - 1 + (j + 2) * (4 * case.pairs - 1)
            n = case.opened * (3 + j) + case.closed * excited + case.compact * (j + 2)
            assert int(row[f"j{j}_rank"]) == n
            waves.extend((2 * j + 1) * fb.threshold(r)[1])
        np.testing.assert_allclose(
            waves, [float(row[k + "_kev_b"]) for k in coupled_study.LABELS], atol=0, rtol=1e-9
        )
        assert min(waves) > 0


def test_radial_and_intrinsic_controls():
    radial = rows(SCATTERING / "radial.csv")
    assert len(radial) == 400
    for radius in plateau_study.RADII:
        group = [r for r in radial if float(r["radius_fm"]) == radius]
        maxima = []
        for n in (18, 20):
            x = [float(r["relative_squared_error"]) for r in group if int(r["opened"]) == n]
            assert len(x) == 20
            maxima.append(max(x))
        assert maxima[1] < 0.001 < maxima[0]
    tails = [r for r in rows(ROOT / "tails.csv") if r["model"] == "production12"]
    assert len(tails) == 126
    assert all(r["opposite_sign"] == "False" and float(r["relative_error"]) < 0.052 for r in tails)
    pilot = rows(ROOT / "pilot.csv")
    for c in ("j0_p_kev_b", "j0_n_kev_b"):
        for n in (18, 19, 20):
            part = [float(r[c]) for r in pilot if int(r["opened"]) == n and int(r["radius"]) <= 44]
            assert len(part) == 5
            if n == 20:
                assert max(part) / min(part) < 1.005


def test_conditioning_and_matching_controls():
    cases, _ = plateau_study.schedule()
    data = rows(SCATTERING / "diagnostics.csv")
    assert len(data) == 2 * len(cases)
    assert len(rows(SCATTERING / "screen.csv")) == 60
    for r in data:
        assert r["accepted"] == "True" and r["status"] == "accepted"
        assert int(r["norm_failure"]) == int(r["energy_failure"]) == 0
        assert float(r["max_relative_correction"]) < 2e-10
        assert float(r["max_relative_residual"]) < 1e-8
        assert 0 < float(r["open_pivot"]) <= 1
        assert 0 < float(r["open_identity_error"]) < 1e-10
        for k in ("moment_flux_change", "transported_flux_change", "endpoint_relative"):
            assert float(r[k]) < 1e-7
    for radius in plateau_study.RADII:
        native = coupled.load(SCATTERING / f"native/r{radius}.npz")
        target = plateau_study.Case(radius=radius).name
        for a, b in zip(native, coupled.load(SCATTERING / (target + ".npz")), strict=True):
            assert a.radius == radius
            np.testing.assert_allclose(
                surface_transport.relocate(a).coefficients, b.coefficients, rtol=1e-11, atol=0
            )
    for table, n in (("transport", 30), ("relocation", 6), ("exterior", 18)):
        data = rows(SCATTERING / (table + ".csv"))
        assert len(data) == n and max(float(r["max_current_change"]) for r in data) < 1e-9
    native = rows(ROOT / "native_transport.csv")
    assert len(native) == 225
    assert len(rows(ROOT / "transport.csv")) == 45
    for r in native:
        assert int(r["drives"]) == 4 and int(r["temperatures"]) == 2
        for k, v in r.items():
            if k.endswith("_change_pct"):
                assert 0 <= float(v) < 0.1
                if float(r["native_fm"]) == 40:
                    assert float(v) < 1e-9


@pytest.mark.parametrize(
    "mode,file,count", [("driven", "channel_driven", 180), ("thermal", "thermal_variations", 90)]
)
def test_all_partial_rates_against_fixed_settings(mode, file, count):
    scans = defaultdict(list)
    cases, seq = plateau_study.schedule()
    for entry in seq:
        scans[entry["series"]].append(entry["case"])
    lookup = defaultdict(dict)
    fields = KEY + ("temperature_k",) + (("phase_deg",) if mode == "driven" else ())
    for r in rows(DATA / (file + ".csv")):
        k = tuple(r[f] for f in fields)
        rates = np.array([10 ** float(r[f"log10_{c}_s"]) for c in RATES])
        assert r["case"] not in lookup[k] and np.all(rates > 0)
        lookup[k][r["case"]] = rates
        np.testing.assert_allclose(
            [rates[:6:2].sum(), rates[1:6:2].sum(), rates[:6].sum()], rates[-3:], rtol=1e-11, atol=0
        )
    assert len(lookup) == count and all(set(group) == cases.keys() for group in lookup.values())
    index = {
        (r["material"], r["channel"]): r for r in rows(ROOT / "channels.csv") if r["mode"] == mode
    }
    assert len(index) == 10 * len(RATES)
    for material in {k[0] for k in lookup}:
        settings = [g for k, g in lookup.items() if k[0] == material]
        changes, ranges = {}, {}
        for series, names in scans.items():
            v = np.array([[s[name] for s in settings] for name in names])
            changes[series] = 100 * abs(v[1:] / v[:-1] - 1).max(axis=1)
            ranges[series] = 100 * (v.max(axis=0) / v.min(axis=0) - 1).max(axis=0)
        x = np.array([list(g.values()) for g in settings])
        last = np.array([g[scans["combined"][-1]] for g in settings])
        tests = {
            "max_step_pct": np.vstack(list(changes.values())).max(axis=0),
            "final_three_max_pct": np.vstack([a[-3:] for a in changes.values()]).max(axis=0),
            "radius_step_pct": changes["join"].max(axis=0),
            "radius_span_pct": ranges["join"],
            "max_single_scan_span_pct": np.vstack(list(ranges.values())).max(axis=0),
            "max_deviation_from_largest_pct": 100 * abs(x / last[:, None] - 1).max(axis=(0, 1)),
            "all_cases_span_pct": 100 * (x.max(axis=1) / x.min(axis=1) - 1).max(axis=0),
        }
        for j, c in enumerate(RATES):
            r = index[material, c]
            assert int(r["settings"]) == len(settings)
            for field, vals in tests.items():
                assert float(r[field]) == pytest.approx(vals[j], abs=1e-10)
            assert r["every_step_pass"] == str(tests["max_step_pct"][j] < LIMIT_PCT)
            assert r["all_cases_span_pass"] == str(tests["all_cases_span_pct"][j] < LIMIT_PCT)


def test_crystal_leaders_and_conditional_energy_budgets(tmp_path):
    gains = rows(ROOT / "gains.csv")
    assert len(gains) == 10
    for leader, g in zip(rows(ROOT / "rates.csv"), gains, strict=True):
        assert leader["material"] == g["material"] and int(g["breakeven_solutions"]) == 0
        total = math.fsum(float(leader[k + "_s"]) for k in CHANNELS)
        assert total == pytest.approx(float(g["reference_rate_per_pair_s"]), rel=1e-11, abs=0)
        gain = float(leader["output_ev"]) / float(leader["positive_work_ev"])
        assert gain == pytest.approx(float(g["reference_gain"]), rel=1e-11, abs=0)
        assert (
            0
            < float(g["minimum_best_gain"])
            <= float(leader["gain"])
            <= float(g["maximum_best_gain"])
            < 1
        )
    source = tmp_path / "expanded"
    source.symlink_to(DATA, target_is_directory=True)
    tables = plateau_report.render(tmp_path, ROOT.parent / "nuclear/window_bound.csv")
    assert len(tables["ceilings"]) == 760
    assert max(r["gain_ceiling"] for r in tables["ceilings"]) < 1
    for name in tables:
        assert rows(tmp_path / (name + ".csv")) == rows(ROOT / (name + ".csv"))


def test_direct_native_rates_at_each_join():
    paths = rows(ROOT / "native_rates.csv")
    assert len(paths) == 5 * (180 + 90)
    records = rows(ROOT / "native_channels.csv")
    assert len(records) == 20
    for mode, source in (("thermal", "thermal_variations"), ("driven", "channel_driven")):
        fields = KEY + ("temperature_k",) + (("phase_deg",) if mode == "driven" else ())
        lookup = defaultdict(dict)
        for row in paths:
            if row["mode"] == mode:
                key = tuple(row[f] for f in fields)
                lookup[key][int(row["native_fm"])] = [
                    10 ** float(row[f"log10_{k}_s"]) for k in RATES
                ]
        assert len(lookup) == (180 if mode == "driven" else 90)
        at40 = plateau_study.Case(radius=40).name
        for row in rows(DATA / (source + ".csv")):
            if row["case"] == at40:
                key = tuple(row[f] for f in fields)
                np.testing.assert_allclose(
                    lookup[key][40],
                    [10 ** float(row[f"log10_{k}_s"]) for k in RATES],
                    rtol=1e-10,
                    atol=0,
                )
        for r in records:
            if r["mode"] != mode:
                continue
            x = np.array(
                [
                    [v[a] for a in plateau_study.RADII]
                    for k, v in lookup.items()
                    if k[0] == r["material"]
                ]
            )
            assert len(x) == int(r["settings"])
            span = 100 * (x.max(axis=1) / x.min(axis=1) - 1).max(axis=0)
            for label, observed in zip(RATES, span, strict=True):
                assert float(r[f"max_{label}_span_pct"]) == pytest.approx(observed, abs=1e-10)


def test_historical_comparison_matches_both_replays():
    previous = ROOT.parent / "interior/expanded"
    history = rows(ROOT / "previous.csv")
    assert len(history) == 270
    for mode, filename in (("driven", "channel_driven"), ("thermal", "thermal_variations")):
        fields = KEY + ("temperature_k",) + (("phase_deg",) if mode == "driven" else ())

        def key(r):
            return tuple(r[k] for k in fields)

        old = {key(r): r for r in rows(previous / "joint_precision.csv") if r["mode"] == mode}
        new = {key(r): r for r in rows(DATA / (filename + ".csv")) if r["case"] == "primary"}
        comparison = {key(r): r for r in history if r["mode"] == mode}
        assert comparison.keys() == new.keys() == old.keys()
        for k, r in comparison.items():
            seconds = float(new[k]["duration_fs"]) * 1e-15 if mode == "driven" else 1.0
            for label, field in (("p", "proton"), ("n", "neutron"), ("rate", "total")):
                assert float(r["previous_" + label + "_s"]) * seconds == pytest.approx(
                    float(old[k][field]), rel=1e-9, abs=0
                )
            for label in RATES:
                a = float(r["previous_" + label + "_s"])
                b = float(r["reference_" + label + "_s"])
                assert b == pytest.approx(
                    10 ** float(new[k]["log10_" + label + "_s"]), rel=1e-11, abs=0
                )
                assert float(r[label + "_change_pct"]) == pytest.approx(
                    100 * (b / a - 1), abs=1e-10
                )
