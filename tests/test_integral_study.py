"""Checks on accepted and rejected spaces in the integral precision study."""

import math
from collections import defaultdict
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest
from test_continuum_archive import CHANNELS, inventory, rows

from cf import coupled, expanded, shifted
from cf import four_body as fb
from cf import integral_study as scan

DATA = Path(__file__).resolve().parents[1] / "results/integrals/expanded"
SCATTERING = DATA / "scattering"


def test_rank_selection_preserves_anchor_and_excludes_duplicate(monkeypatch):
    monkeypatch.setattr(scan, "COMPACT", (1, 4))
    monkeypatch.setattr(scan, "ANCHOR", 1)
    # Six candidate columns, each almost parallel to the first anchor.
    # Make the last an exact duplicate and vary the scales to force pivoting.
    features = np.eye(8)
    features[0, 2:] = 1.0
    features[2:, 2:] = np.diag(np.sqrt([5e-9, 5e-6, 5e-8, 5e-10, 5e-7, 0.0]))
    features[:, -1] = features[:, 2]
    n = features.T @ features
    p = expanded.Pencil(2 * n, n, features[:3], np.ones(2), 0, 0, 0, np.array([]), np.array([]))
    b, order, pivots = scan.choose(p, 0)
    assert b == 2 and len(order) == 5
    assert np.all(np.diff(pivots) < 0)
    assert len({0, 5}.intersection(order)) == 1
    q, sizes = scan.restricted(p, b, order, pivots)
    assert sizes == [3, 4, 5, 6, 7]
    np.linalg.cholesky(q.n)
    np.testing.assert_array_equal(q.s, features[:3, np.r_[:b, b + order]])
    np.testing.assert_array_equal(q.h, 2 * q.n)
    with pytest.raises(ArithmeticError, match="distinct"):
        scan.restricted(p, b, order, np.ones(5))
    p.n[0, 0] = -1
    with pytest.raises(ArithmeticError, match="anchor"):
        scan.choose(p, 0)


def test_archive_matches_spaces_and_outgoing_fluxes():
    cases, seq = scan.schedule()
    data = inventory(DATA)
    assert {p.stem for p in SCATTERING.glob("*.npz")} == data.keys() == cases.keys()
    assert rows(SCATTERING / "sequence.csv") == [dict(r, size=str(r["size"])) for r in seq]
    spectra = defaultdict(list)
    for r in rows(SCATTERING / "clusters.csv"):
        s = spectra[int(r["step"]), r["cluster"]]
        assert int(r["state"]) == len(s)
        s.append(float(r["energy_mev"]))
    pairs = defaultdict(list)
    for r in rows(SCATTERING / "selection.csv"):
        pairs[int(r["J"])].append(float(r["squared_residual"]))
    diagnostics = rows(SCATTERING / "diagnostics.csv") + rows(SCATTERING / "condensed.csv")
    checks = {(r["case"], int(r["J"])): r for r in diagnostics}
    assert len(checks) == len(diagnostics) == 2 * len(cases)
    for name, case in cases.items():
        item = data[name]
        assert all(item[k] == str(v) for k, v in asdict(case).items())
        if case.step >= 0:
            d, t, h = (spectra[case.step, label] for label in "dth")
            assert len(d) == 14 + 2 * case.step and len(t) == len(h) == 100 + 4 * case.step
            q = [2 * d[0] - t[0], 2 * d[0] - h[0]]
        else:
            q = [float(item[c]) for c in ("qp_mev", "qn_mev")]
        waves = []
        for j, bd in zip((0, 2), coupled.load(SCATTERING / (name + ".npz")), strict=True):
            assert bd.J == j and isinstance(bd, shifted.Response)
            np.testing.assert_allclose(bd.release, q, rtol=1e-12)
            r = checks[name, j]
            extra = sum(v >= 10.0**-case.exponent for v in pairs[j])
            assert int(item[f"j{j}_rank"]) == int(r["dimension"]) == case.dimensions(j, extra)
            assert 0 <= float(r["moment_flux_change"]) < 1e-7
            if case.solver == "refined":
                assert 0 <= float(r["refined_residual"]) < 1e-12
            else:
                assert min(float(r[k]) for k in ("norm_margin", "energy_margin")) > 0
            waves.extend((2 * j + 1) * fb.threshold(bd)[1])
        np.testing.assert_allclose(waves, [float(item[c + "_kev_b"]) for c in CHANNELS], rtol=1e-9)
        for k, label in enumerate("pn"):
            assert math.fsum(waves[k::2]) == pytest.approx(float(item[f"s{label}_kev_b"]))


def test_original_failure_and_independent_compact_controls():
    margins = rows(SCATTERING / "margins.csv")
    assert len(margins) == 2 * (4 * 8 + 6 * 7)
    for r in margins:
        if r["trial"] == "closed" and int(r["split_fm"]) in (24, 26):
            failed = r["J"] == "2" and r["split_fm"] == "24" and int(r["closed"]) >= 8
            assert r["status"] == ("indefinite" if failed else "positive")
            assert (float(r["norm_margin"]) < 0) == failed
        if r["opened"] == "20":
            assert r["status"] == "uncut_failure" and not r["norm_margin"]
    selection = rows(SCATTERING / "selection.csv")
    data = inventory(DATA)
    for j, trial in zip((0, 2), rows(SCATTERING / "joint.csv"), strict=True):
        pick = [r for r in selection if int(r["J"]) == j]
        fixed = int(trial["fixed"])
        total = int(trial["attempted"])
        assert fixed == int(data["grid3"][f"j{j}_rank"])
        assert fixed < int(trial["first_nonpositive_pivot"]) <= total
        assert fixed + len(pick) == int(trial["retained"]) < total
        assert [int(r["order"]) for r in pick] == list(range(len(pick)))
        ix = {int(r["extra_index"]) for r in pick}
        assert len(ix) == len(pick) and min(ix) >= 0 and max(ix) < total - fixed
        assert all(float(r["squared_residual"]) >= 1e-10 for r in pick)
    metrics = rows(SCATTERING / "metric.csv")
    assert all(0 < float(r["norm_rcond"]) <= 1 for r in metrics)
    assert all(float(r["lower_bound_mev"]) == -35 for r in metrics)
    assert {(k, str(j)) for k in ("primary", "selected10") for j in (0, 2)} <= {
        (r["case"], r["J"]) for r in metrics
    }


def test_endpoint_checks_and_independent_elimination():
    checks = rows(SCATTERING / "endpoints.csv")
    assert {(r["case"], int(r["J"]), float(r["energy_ev"])) for r in checks} == {
        ("primary", j, e) for j in (0, 2) for e in (0, 100)
    }
    assert max(float(r["derivative_error"]) for r in checks) < 1e-12
    grid = np.linspace(0, shifted.LIMIT, 41)
    direct = coupled.load(SCATTERING / "compact448.npz")
    reduced = coupled.load(SCATTERING / "open15_r26.npz")
    for a, b in zip(direct, reduced, strict=True):
        np.testing.assert_allclose(a.react(grid)[1], b.react(grid)[1], rtol=2e-6, atol=0)


def test_precision_controls():
    controls = rows(SCATTERING / "precision.csv")
    for j in (0, 2):
        by_mode = {r["case"]: r for r in controls if int(r["J"]) == j}
        for field in ("max_abs_norm_difference", "max_abs_h_difference"):
            assert float(by_mode["precision_wide"][field]) == 0.0
            assert (
                0
                < float(by_mode["precision_mixed"][field])
                < float(by_mode["precision_binary"][field]) / 10
            )
    variants = rows(DATA / "variations.csv")
    for k in ("log10_events", "log10_gain"):

        def vector(mode):
            return np.array([float(r[k]) for r in variants if r["case"] == "precision_" + mode])

        ref = vector("wide")
        assert len(ref) == 180
        assert np.max(abs(10 ** (vector("mixed") - ref) - 1)) < 1e-9
