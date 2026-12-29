"""Check the two-sided projection against the original solutions and the crystal archive."""

from collections import Counter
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

from cf import coupled, coupled_study, paired_study, restricted_archive, restricted_study
from cf import four_body as fb

ROOT = Path(__file__).resolve().parents[1] / "results"
DATA = ROOT / "restricted/expanded"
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


def test_sequence_ranks_and_thresholds():
    cases, seq = restricted_study.schedule()
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    assert {p.stem for p in SCATTERING.glob("*.npz")} == cases.keys()
    records = rows(SCATTERING / "convergence.csv")
    assert [r["case"] for r in records] == list(cases)
    for row in records:
        name = row["case"]
        t = cases[name]
        fields = dict(asdict(t), product_start=t.product_start or t.split_fm)
        assert {k: int(row[k]) for k in fields} == fields
        parts = []
        for j, bd in zip((0, 2), coupled.load(SCATTERING / f"{name}.npz"), strict=True):
            assert bd.radius == 40 and bd.J == j
            assert t.rank(j) == int(row[f"j{j}_rank"])
            np.testing.assert_array_equal(bd.release, [float(row["qp_mev"]), float(row["qn_mev"])])
            parts.extend((2 * j + 1) * fb.threshold(bd)[1])
        np.testing.assert_allclose(
            parts, [float(row[x + "_kev_b"]) for x in coupled_study.LABELS], rtol=1e-9, atol=0
        )
        np.testing.assert_allclose(
            [sum(parts[::2]), sum(parts[1::2])],
            [float(row[x]) for x in ("sp_kev_b", "sn_kev_b")],
            rtol=1e-9,
        )


def test_rank_zero_recovers_prior_crystal_inputs():
    old = {v: k for k, v in paired_study.schedule()[0].items()}
    checked = 0
    for name, t in restricted_study.schedule()[0].items():
        if t.tail_rank:
            continue
        fields = asdict(t)
        fields.pop("tail_rank")
        prior = old[paired_study.Trial(**fields)]
        for a, b in zip(
            coupled.load(SCATTERING / f"{name}.npz"),
            coupled.load(ROOT / f"paired/expanded/scattering/{prior}.npz"),
            strict=True,
        ):
            np.testing.assert_array_equal(a.coefficients, b.coefficients)
            np.testing.assert_array_equal(a.release, b.release)
        checked += 1
    assert checked == 7


def test_rebuild_primary_from_uncut_reductions():
    saved = restricted_archive.load(DATA.parent / "reduced")
    ref = restricted_study.schedule()[0]["primary"]
    for r in coupled.load(SCATTERING / "primary.npz"):
        _, b, _ = restricted_study.response(saved[r.J, 9, 9], ref)
        grid = np.linspace(0, 1e-4, 11)
        np.testing.assert_allclose(b.react(grid)[1], r.react(grid)[1], rtol=1e-9, atol=0)


def test_positivity_and_independent_checks():
    passed = {}
    attempts = rows(SCATTERING / "screen.csv")
    for r in attempts:
        j, t, s, d, p = (int(r[f]) for f in ("J", "rank", "split_fm", "entrance", "products"))
        ok = not (int(r["norm_failure"]) or int(r["energy_failure"]))
        passed[t, s, d, p, j] = ok
        if t == 18:
            assert int(r["norm_failure"]) == 0 and int(r["energy_failure"]) > 0
        if ok:
            assert min(float(r[f + "_pivot"]) for f in ("norm", "energy")) > 0
        th = r["weighted_threshold_kev_b"]
        assert bool(th) == (ok and d == p and d <= 17)
        if th:
            assert float(th) > 0
    assert len(attempts) == len(passed) == 3328
    paired = Counter(
        t for (t, s, d, p, j), v in passed.items() if j == 0 and v and passed[t, s, d, p, 2]
    )
    assert paired == {0: 57, 1: 50, 2: 52, 3: 37, 4: 12}
    cases, _ = restricted_study.schedule()
    for b in cases.values():
        if (b.grid, b.closed, b.product_start) == (9, 9, None):
            assert all(passed[b.tail_rank, b.split_fm, b.entrance, b.products, j] for j in (0, 2))
    checks = rows(SCATTERING / "diagnostics.csv")
    assert len(checks) == 2 * len(cases)
    for r in checks:
        assert r["norm_failure"] == r["energy_failure"] == "0"
        assert float(r["moment_flux_change"]) < 1e-7
    for name, count, key in (
        ("endpoints", 12, "max_current_relative"),
        ("relocation", 6, "max_current_change"),
        ("exterior", 18, "max_current_change"),
    ):
        table = rows(SCATTERING / (name + ".csv"))
        assert len(table) == count and max(float(x[key]) for x in table) < 1e-10
    assert rows(SCATTERING / "refinement.csv") == rows(
        ROOT / "paired/expanded/scattering/refinement.csv"
    )
    summary = {x["series"]: x for x in rows(DATA.parent / "stability.csv")}
    assert summary["intrinsic"]["status"] == "stable"
    assert summary["projection"]["status"] == summary["join_16_t2"]["status"] == "unstable"
    assert float(summary["projection"]["max_events_change_pct"]) == pytest.approx(
        8.30424, abs=0.0001
    )
