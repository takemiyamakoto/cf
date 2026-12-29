"""Independent checks of the archived reaction rates and the scope of the grid claim."""

import math
from collections import defaultdict
from pathlib import Path

import numpy as np
import pytest

from cf import approach, refined_compare, refined_nuclear, study
from cf import refined_replay as rr
from cf.resolved_compare import LIMIT_PCT

ROOT = Path(__file__).resolve().parents[1] / "results/refined"


def table(name):
    return rr._read(ROOT / (name + ".csv"))


def test_scattering_repeat_and_joint_dimension():
    directory = ROOT / "nuclear/scattering"
    cases = refined_nuclear.schedule()[0]
    assert len(cases) == 23
    assert {p.stem for p in directory.glob("*.npz")} == cases.keys()
    controls = table("nuclear/scattering/validation")
    assert {int(r["J"]) for r in controls} == {0, 2}
    for row in controls:
        assert (
            max(
                float(row[k])
                for k in (
                    "max_release_delta_mev",
                    "native_series_relative",
                    "moved_series_relative",
                    "max_current_relative",
                    "threshold_relative",
                )
            )
            < 1e-9
        )
    joint = next(r for r in table("nuclear/scattering/convergence") if r["case"] == rr.LARGEST)
    assert (int(joint["j0_rank"]), int(joint["j2_rank"])) == (4792, 6414)
    assert len(table("nuclear/scattering/transport")) == 48


def test_complete_surfaces_and_controls(monkeypatch):
    monkeypatch.chdir(ROOT.parents[1])
    entries = {(name, m, q) for name, m, q, _ in rr.surfaces(ROOT, verify=True)}
    controls = table("symmetry")
    assert len(controls) == 90 and sum(r["eligible"] == "True" for r in controls) == 62
    assert len({k[0] for k in entries}) == 39
    assert len(entries) > 45
    for mode in rr.MODES:
        found = defaultdict(set)
        for r in table(mode):
            key = r["path"], int(r["mesh"]), r["quadrature"]
            setting = r["case"], rr._protocol(mode, r)
            assert setting not in found[key]
            found[key].add(setting)
        assert set(found) == entries
        assert {len(g) for g in found.values()} == {23 * len(rr._expected(mode))}
    assert len(table("ceilings")) == 4 * len(entries)


@pytest.mark.parametrize(
    ("mode", "filename"), [("driven", "channel_driven"), ("thermal", "thermal_variations")]
)
def test_compare_each_setting_to_itself(mode, filename):
    data = table(mode)
    reference = rr._read(ROOT.parent / "plateau/expanded" / (filename + ".csv"))
    history = refined_compare.compare(mode, reference, data)
    for scan, expected in (("previous", 1.1249442), ("union", 1.1249442), ("refined", 0.975832)):
        spread = max(r["span_pct"] for r in history if r["scan"] == scan and r["channel"] == "j0_n")
        assert spread == pytest.approx(expected, abs=1e-5)
    by_key = defaultdict(list)
    for r in data:
        k = r["path"], r["mesh"], r["quadrature"], rr._protocol(mode, r)
        by_key[k].append([float(r[m]) for m in rr.LOGS])
    largest = np.max(np.ptp(list(by_key.values()), axis=1), axis=0)
    spread = 100 * (10**largest - 1)
    for c, v in zip(rr.RATES, spread, strict=True):
        results = [
            float(r[f"max_{c}_span_pct"]) for r in table("nuclear_spans") if r["mode"] == mode
        ]
        assert v == pytest.approx(max(results), abs=1e-9)
        assert v < LIMIT_PCT


def test_coverage_requires_three_recent_changes_in_every_setting():
    paths = defaultdict(set)
    for name, c, *_ in approach.paths():
        paths[c.name].add(name)
    summary = []
    for mode in rr.MODES:
        stats, _, _ = rr.compare(mode, table(mode), sorted(refined_nuclear.schedule()[0]))
        summary.extend(stats)
    coverage = rr.coverage(paths, summary)
    assert len(coverage) == 10
    assert [{k: str(v) if v is not None else "" for k, v in r.items()} for r in coverage] == table(
        "coverage"
    )
    for r in coverage:
        if r["both_stable"]:
            assert r["inner_min_increases"] >= 3 and r["outer_min_increases"] >= 3
            assert max(r["inner_max_recent_pct"], r["outer_max_recent_pct"]) < LIMIT_PCT


def test_partial_rate_energy_and_fixed_window():
    releases = {
        r["case"]: (float(r["qp_mev"]), float(r["qn_mev"]))
        for r in table("nuclear/scattering/convergence")
    }

    def key(r):
        return r["path"], r["mesh"], r["quadrature"], r["phase_deg"]

    ceilings = {key(r): r for r in table("ceilings")}
    for r in table("driven"):
        gains = ceilings[key(r)]
        dt = float(r["duration_fs"]) * 1e-15
        rates = [10 ** float(r[k]) for k in rr.LOGS]
        assert math.isclose(sum(rates[:6]), rates[-1], rel_tol=1e-10)
        assert math.isclose(dt * rates[-1], 10 ** float(r["log10_events"]), rel_tol=1e-10)
        energy = dt * 1e6 * sum(q * sum(rates[i:6:2]) for i, q in enumerate(releases[r["case"]]))
        work = float(r["positive_work_ev"])
        assert work == float(gains["positive_work_ev"]) > 0
        q = 10 ** float(r["log10_gain"])
        assert math.isclose(energy / work, q, rel_tol=1e-10)
        assert 0 < q < float(gains["gain_ceiling"]) < 1
        assert float(r["temperature_k"]) == study.Plan().drive_temperature_k
    assert len(table("leaders")) == 20
