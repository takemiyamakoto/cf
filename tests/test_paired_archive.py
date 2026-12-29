"""Recompute consistency checks from the enlarged cluster archive."""

import json
import math
from collections import Counter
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

from cf import coupled, coupled_study, paired_study
from cf import four_body as fb

DATA = Path(__file__).resolve().parents[1] / "results/paired/expanded"
SCATTERING = DATA / "scattering"


def test_thermal_sums_and_variations():
    check_thermal_sums_and_variations(DATA)


def test_window_budgets_driven_events_and_gains():
    check_window_budgets_driven_events_and_gains(DATA)


def test_coherent_events_from_fresh_trajectory():
    check_coherent_events_from_fresh_trajectory(DATA)


def test_stability_archive():
    check_stability_archive(DATA)


def test_cases_surfaces_and_ranks():
    cases, seq = paired_study.schedule()
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    assert {p.stem for p in SCATTERING.glob("*.npz")} == cases.keys()
    records = rows(SCATTERING / "convergence.csv")
    assert [r["case"] for r in records] == list(cases)
    observed = Counter((int(r["grid"]), r["cluster"]) for r in rows(SCATTERING / "spectra.csv"))
    for row in records:
        key = row["case"]
        b = cases[key]
        assert int(row["split_fm"]) == b.split_fm
        assert int(row["product_start"]) == (b.product_start or b.split_fm)
        assert int(row["closed"]) == b.closed
        nd, nt, nh = (observed[b.grid, c] for c in ("d", "t", "he3"))
        assert nt == nh == 100 + 4 * b.grid and nd == 14 + 2 * min(6, b.grid)
        parts = []
        for j, bd in zip((0, 2), coupled.load(SCATTERING / f"{key}.npz"), strict=True):
            assert bd.radius == 40 and bd.J == j
            np.testing.assert_array_equal(bd.release, [float(row["qp_mev"]), float(row["qn_mev"])])
            rank = (
                b.entrance
                + (j + 2) * (b.products + 448)
                + b.closed * (nd * (nd + 1) // 2 - 1 + (2 + j) * (nt - 1))
            )
            assert rank == b.rank(j) == int(row[f"j{j}_rank"])
            parts.extend((2 * j + 1) * fb.threshold(bd)[1])
        np.testing.assert_allclose(
            parts, [float(row[x + "_kev_b"]) for x in coupled_study.LABELS], rtol=1.0e-9, atol=0
        )
        np.testing.assert_allclose(
            [sum(parts[::2]), sum(parts[1::2])],
            [float(row[x + "_kev_b"]) for x in ("sp", "sn")],
            rtol=1.0e-9,
        )


def test_admission_and_precision_evidence():
    cases, _ = paired_study.schedule()
    attempts = rows(SCATTERING / "screen.csv")
    assert len(attempts) == 608
    passed = {}
    for x in attempts:
        ok = not int(x["norm_failure"]) and not int(x["energy_failure"])
        assert ok == (x["accepted"] == "True")
        if ok:
            assert min(float(x[k + "_pivot"]) for k in ("norm", "energy")) > 0
        passed[tuple(int(x[k]) for k in ("J", "split_fm", "entrance", "products"))] = ok
    assert len(passed) == len(attempts) and 0 < sum(passed.values()) < len(attempts)
    for b in cases.values():
        if (b.grid, b.closed, b.product_start) == (9, 9, None):
            assert all(passed[j, b.split_fm, b.entrance, b.products] for j in (0, 2))
    checks = rows(SCATTERING / "diagnostics.csv")
    assert len(checks) == 2 * len(cases)
    for r in checks:
        assert r["norm_failure"] == r["energy_failure"] == "0"
        assert float(r["moment_flux_change"]) < 1e-7
    refine = rows(SCATTERING / "refinement.csv")
    assert Counter(x["form"] for x in refine) == dict.fromkeys(
        ["norm", "positive", "collision", "inverse1", "inverse2", "inverse3"], 20
    )
    assert max(float(x["last_relative_correction"]) for x in refine) < 2.0e-10
    (witness,) = rows(SCATTERING / "witness.csv")
    assert float(witness["rayleigh"]) < 0 and int(witness["closed"]) == 10
    for name, count, key in (
        ("endpoints", 12, "max_current_relative"),
        ("relocation", 6, "max_current_change"),
        ("exterior", 18, "max_current_change"),
    ):
        table = rows(SCATTERING / (name + ".csv"))
        assert len(table) == count and max(float(x[key]) for x in table) < 1e-10


def test_multiprecision_crystal_readout_and_leaders():
    check_multiprecision_readout(DATA)


def check_multiprecision_readout(base):
    summary = json.loads((base / "summary.json").read_text())
    qp, qn = summary["j0_release_mev"]
    audit = rows(base / "precision_audit.csv")
    assert Counter(r["mode"] for r in audit) == dict(thermal=90, driven=180)
    fields = ("material", "bond", "strain", "mesh", "temperature_k", "phase_deg")

    def key(r):
        return tuple(r[k] for k in fields)

    driven = {key(r): r for r in rows(base / "driven.csv") if r["variant"] == "direct"}
    assert len(driven) == 180
    best = {}
    for r in audit:
        assert int(r["digits"]) >= 50 and float(r["total_relative"]) < 1e-10
        p, n = float(r["proton"]), float(r["neutron"])
        assert math.isclose(p + n, float(r["total"]), rel_tol=1e-13)
        output = 1.0e6 * (qp * p + qn * n)
        assert math.isclose(output, float(r["output"]), rel_tol=1e-13)
        if r["mode"] == "driven":
            d = driven[key(r)]
            gain = output / float(d["positive_work_ev"])
            assert math.isclose(gain, float(r["gain"]), rel_tol=1e-13)
            assert math.isclose(gain, 10 ** float(d["log10_gain"]), rel_tol=1e-10)
            path = key(r)[:3]
            if int(d["mesh"]) == max(int(x[3]) for x in driven if x[:3] == path):
                best[r["material"]] = max(best.get(r["material"], 0.0), gain)
    leaders = rows(base / "leaders.csv")
    assert len(best) == len(leaders) == 10
    for d in leaders:
        assert math.log10(best[d["material"]]) == pytest.approx(float(d["log10_gain"]), abs=1.0e-9)
    assert max(best.values()) < 1 and summary["all_rows"]["parity_count"] == 0
