"""Verify the higher-precision crystal archive and independently select its leaders."""

import json
import math
from collections import defaultdict
from pathlib import Path

import pytest
from test_continuum_archive import (
    check_coherent_events_from_fresh_trajectory,
    check_stability_archive,
    check_thermal_sums_and_variations,
    check_window_budgets_driven_events_and_gains,
    rows,
)

DATA = Path(__file__).resolve().parents[1] / "results/integrals/expanded"


def test_thermal_sums_and_variations():
    check_thermal_sums_and_variations(DATA)


def test_window_budgets_driven_events_and_gains():
    check_window_budgets_driven_events_and_gains(DATA)


def test_coherent_events_from_fresh_trajectory():
    check_coherent_events_from_fresh_trajectory(DATA)


def test_stability_archive():
    check_stability_archive(DATA)


def test_leaders_and_summary_from_branch_energy():
    summary = json.loads((DATA / "summary.json").read_text(encoding="utf-8"))
    drives = rows(DATA / "driven.csv")
    leaders = rows(DATA / "leaders.csv")
    assert summary["j0_release_mev"] == summary["j2_release_mev"]
    qp, qn = summary["j0_release_mev"]

    def gain(row):
        energy = math.fsum(
            q * 10 ** float(row["log10_" + branch]) for q, branch in ((qp, "p"), (qn, "n"))
        )
        return 1e6 * energy / float(row["positive_work_ev"])

    # Choose the mesh for each bond and strain before comparing drive phases.
    paths = defaultdict(list)
    for r in drives:
        if r["variant"] == "direct":
            paths[r["material"], r["bond"], r["strain"]].append(r)
    preferred = defaultdict(list)
    for (material, _, _), group in paths.items():
        finest = max(int(r["mesh"]) for r in group)
        preferred[material].extend(r for r in group if int(r["mesh"]) == finest)
    assert len(paths) == 39
    assert len(leaders) == len(preferred) == 10
    winners = [max(group, key=gain) for group in preferred.values()]
    assert leaders == sorted(winners, key=gain, reverse=True)
    for leader in leaders:
        assert float(leader["log10_gain"]) == pytest.approx(math.log10(gain(leader)), abs=1e-10)

    for name, group, count in (
        ("all_rows", drives, 720),
        ("direct", [r for path in paths.values() for r in path], 180),
        ("preferred", [r for material in preferred.values() for r in material], 156),
    ):
        result = summary[name]
        assert result["count"] == len(group) == count
        assert result["parity_count"] == sum(gain(r) >= 1 for r in group)
        best = max(group, key=gain)
        assert result["best"]["log10_gain"] == pytest.approx(math.log10(gain(best)), abs=1e-10)
        assert {k: "" if v is None else str(v) for k, v in result["best"].items()} == best
