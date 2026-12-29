"""Recheck the restricted four-body calculation and its coherent crystal replay."""

import ast
import math
from dataclasses import asdict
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

from cf import coupled, coupled_study, interior_report, interior_study
from cf import four_body as fb

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "interior/expanded"
SCATTERING = DATA / "scattering"


def test_thermal_sums_and_variations():
    check_thermal_sums_and_variations(DATA)


def test_window_budgets_driven_events_and_gains():
    check_window_budgets_driven_events_and_gains(DATA)


def test_coherent_events_from_fresh_trajectory():
    check_coherent_events_from_fresh_trajectory(DATA)


def test_stability_archive():
    check_stability_archive(DATA)


def test_multiprecision_crystal_readout_and_leaders():
    check_multiprecision_readout(DATA)


def test_gain_ranges():
    records = interior_report.gains(DATA.parent)
    assert len(records) == 10
    for saved, record in zip(rows(DATA.parent / "gains.csv"), records, strict=True):
        assert record["solutions"] == len(interior_study.schedule()[0])
        assert record["breakeven_solutions"] == 0
        assert (
            0
            < record["minimum_best_gain"]
            <= record["reference_gain"]
            <= record["maximum_best_gain"]
            < 1
        )
        for k, v in record.items():
            if isinstance(v, str):
                assert saved[k] == v
            else:
                assert float(saved[k]) == pytest.approx(v, rel=1e-12, abs=0)


def test_direct_operators_recover_independent_scalar_references():
    ref = rows(ROOT / "restricted/expanded/scattering/restricted.csv")
    exact = {(r["length_fm"], r["split_fm"], r["bra"], r["ket"]): float(r["both_cut"]) for r in ref}
    table = rows(SCATTERING / "operators.csv")
    assert len(table) == 80
    seen = set()
    for r in table:
        a, b = ast.literal_eval(r["bra"]), ast.literal_eval(r["ket"])
        terms = [
            float(r[k + "_mev"]) for k in ("kinetic", "central", "coulomb", "three_body", "tensor")
        ]
        assert math.fsum(terms) == pytest.approx(float(r["hamiltonian_mev"]), abs=1e-13)
        if r["J"] == "0" and all(x in (("dd", 0, 0), ("three", 1, 0, 0)) for x in (a, b)):
            key = (r["length_fm"], r["split_fm"], a[0], b[0])
            assert float(r["norm"]) == pytest.approx(exact[key], rel=1e-11, abs=1e-14)
            seen.add(key)
    assert len(seen) == 12 and seen == exact.keys()
    for field in ("kinetic", "central", "coulomb", "three_body", "tensor"):
        assert max(abs(float(r[field + "_mev"])) for r in table) > 1.0e-7


def test_case_dimensions_and_currents():
    cases, seq = interior_study.schedule()
    assert len(cases) == len({p.stem for p in SCATTERING.glob("*.npz")})
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    records = rows(SCATTERING / "convergence.csv")
    assert [r["case"] for r in records] == list(cases)
    for r in records:
        case = cases[r["case"]]
        assert all(str(v) == r[k] for k, v in asdict(case).items())
        for field, count in (("open_indices", case.opened), ("closed_indices", case.closed)):
            ids = list(map(int, r[field].split()))
            assert len(set(ids)) == len(ids) == count
            assert 0 <= min(ids) <= max(ids) < case.radial_count
            if field == "open_indices" and case.grid == "joint":
                assert {15, 16, 17} <= set(ids)
        parts = []
        for j, b in zip((0, 2), coupled.load(SCATTERING / (r["case"] + ".npz")), strict=True):
            assert b.J == j and b.radius == 40
            np.testing.assert_array_equal(b.release, [float(r["qp_mev"]), float(r["qn_mev"])])
            # Symmetric deuteron products, excited 3+1 channels and compact functions.
            nd = 2 * case.nd
            closed = nd * (nd + 1) // 2 - 1 + (j + 2) * (4 * case.pairs - 1)
            size = case.opened * (3 + j) + closed * case.closed + (j + 2) * case.compact
            assert size == int(r[f"j{j}_rank"])
            parts.extend((2 * j + 1) * fb.threshold(b)[1])
        np.testing.assert_allclose(
            parts, [float(r[x + "_kev_b"]) for x in coupled_study.LABELS], rtol=1e-9, atol=0
        )
        np.testing.assert_allclose(
            [sum(parts[::2]), sum(parts[1::2])],
            [float(r[x]) for x in ("sp_kev_b", "sn_kev_b")],
            rtol=1e-9,
        )


def test_screen_and_precision_controls():
    cases, _ = interior_study.schedule()
    controls = rows(SCATTERING / "screen.csv")
    groups = {c.group for c in cases.values()}
    actual = {
        (r["grid"], int(r["radius"]), int(r["nodes"]), int(r["J"]), int(r["opened"])): r
        for r in controls
    }
    widths = {t.group: t.radial_count for t in cases.values()}
    assert len(controls) == len(actual) == 2 * sum(n - 14 for n in widths.values())
    for group in groups:
        for j in (0, 2):
            for opened in range(15, widths[group] + 1):
                r = actual[(*group, j, opened)]
                assert int(r["norm_failure"]) == 0
                if group == ("small", 26, 16) and opened == 18:
                    assert int(r["energy_failure"]) == 18 and float(r["energy_pivot"]) < 0
                if group == ("small", 26, 40):
                    assert int(r["energy_failure"]) == 0 and float(r["energy_pivot"]) > 0
    diag = rows(SCATTERING / "diagnostics.csv")
    assert len(diag) == 2 * len(cases)
    for r in diag:
        assert r["accepted"] == "True" and r["status"] == "accepted"
        assert int(r["norm_failure"]) == int(r["energy_failure"]) == 0
        assert float(r["max_relative_correction"]) < 2e-10
        assert float(r["max_relative_residual"]) < 1e-8
        assert (
            max(
                float(r[k])
                for k in ("moment_flux_change", "transported_flux_change", "endpoint_relative")
            )
            < 1e-7
        )
    for name, count in (("relocation", 6), ("exterior", 18)):
        table = rows(SCATTERING / (name + ".csv"))
        assert len(table) == count and max(float(r["max_current_change"]) for r in table) < 1e-10


def test_fixed_work_check_covers_every_pulse_and_release(tmp_path):
    ref = ROOT / "nuclear/window_bound.csv"
    saved = rows(DATA.parent / "ceilings.csv")
    assert len(saved) == 760
    assert sum(r["finest_direct"] == "True" and r["dataset"] == "driven" for r in saved) == 156
    assert max(float(r["gain_ceiling"]) for r in saved) < 1
    for r, base in zip(saved, rows(ref), strict=True):
        expected = (
            10 ** float(base["log10_window_bound"])
            * float(r["allowance_ev"])
            / float(base["max_release_ev"])
        )
        assert float(r["gain_ceiling"]) == pytest.approx(expected, rel=1e-10, abs=0)
    broken = tmp_path / "bound.csv"
    text = ref.read_text()
    broken.write_text(text.replace(rows(ref)[0]["positive_work_ev"], "0.25", 1))
    with pytest.raises(ValueError, match="budget"):
        interior_report.ceilings(DATA.parent, broken)


def test_joint_rate_and_status_by_crystal():
    directions = ("deuteron", "trimers", "open", "closed", "join", "compact")
    seq = rows(SCATTERING / "sequence.csv")
    center = next(r["case"] for r in seq if r["series"] == "closed_joint")
    for name in directions:
        if name != "closed":
            assert [r["case"] for r in seq if r["series"] == name + "_joint"][-1] == center
    keys = ("material", "strain", "mesh", "bond", "phase_deg")
    lookup = {
        tuple(r[k] for k in keys): r for r in rows(DATA / "variations.csv") if r["case"] == center
    }
    table = rows(DATA.parent / "joint.csv")
    assert len(table) == len({r["material"] for r in table}) == 10
    for r in table:
        actual = lookup[tuple(r[k] for k in keys)]
        assert r["case"] == center
        assert math.log10(float(r["gain"])) == pytest.approx(float(actual["log10_gain"]), abs=1e-11)
        count = float(r["rate_per_pair_s"]) * float(r["duration_fs"]) * 1e-15
        assert math.log10(count) == pytest.approx(float(actual["log10_events"]), abs=1e-11)
        passed = sum(
            max(float(r[f"{k}_driven_pct"]), float(r[f"{k}_thermal_pct"])) < 1 for k in directions
        )
        assert passed == int(r["passed_scans"])
        assert str(passed == len(directions)) == r["all_scans_stable"]
        maxima = []
        for kind in ("driven", "thermal"):
            x = float(r[f"max_{kind}_rate_pct"])
            assert 0 <= x <= max(float(r[f"{k}_{kind}_pct"]) for k in directions)
            maxima.append(x)
        assert str(max(maxima) < 1) == r["total_rates_stable"]
        if passed == len(directions):
            assert r["total_rates_stable"] == "True"


def test_joint_independent_readout():
    """Match all 270 independent high-precision totals to the actual joint scan."""
    joint = rows(DATA.parent / "joint.csv")
    assert len({r["case"] for r in joint}) == 1
    center = joint[0]["case"]
    keys = ("material", "strain", "bond", "mesh", "levels", "dx_a", "steps")
    for mode, file, axis, total, size in (
        ("driven", "variations.csv", "phase_deg", "log10_events", 180),
        ("thermal", "thermal_variations.csv", "temperature_k", "log10_rate_s", 90),
    ):

        def key(r):
            return tuple(r[k] for k in (*keys, axis))

        ref = {key(r): r for r in rows(DATA / file) if r["case"] == center}
        checks = [r for r in rows(DATA / "joint_precision.csv") if r["mode"] == mode]
        assert len(checks) == len(ref) == size
        for r in checks:
            record = ref.pop(key(r))
            assert int(r["digits"]) == 50
            assert float(r["max_partial_relative"]) < 1e-10
            assert float(r["total"]) == pytest.approx(10 ** float(record[total]), rel=1e-10, abs=0)
            if mode == "driven":
                assert float(r["gain"]) == pytest.approx(
                    10 ** float(record["log10_gain"]), rel=1e-10, abs=0
                )
