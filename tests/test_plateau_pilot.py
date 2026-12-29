"""Check the smaller singlet pilot independently of the production spin pairs."""

import csv
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cf import plateau_pilot as pilot

DATA = Path(__file__).resolve().parents[1] / "results/plateau/pilot.csv"


def test_pilot_schedule_and_transport(monkeypatch, tmp_path):
    integrations = []
    contractions = []

    def make(j, widths, *, nd, nt, compact, jobs):
        assert (j, nd, nt, compact, jobs) == (0, 6, 3, 128, 1)
        return SimpleNamespace(j=j, rows=widths, fit="fit")

    def elements(widths, j, fit, radius, *, jobs, nq):
        assert (j, fit, jobs, nq) == (0, "fit", 1, 32)
        integrations.append((len(widths), radius))
        return "N", "H"

    def contract(b, n, h, radius, *, jobs, closed_ids):
        assert (n, h, jobs, closed_ids) == ("N", "H", 1, [0, 2, 4, 5, 6, 8])
        contractions.append((len(b.rows), radius))
        return b.rows

    def evaluate(widths, case, jobs, *, orthogonal_open):
        assert jobs == 1 and orthogonal_open
        expected = {18: [15, 22, 36], 19: [14.1, 20, 27, 42], 20: [14.1, 16.6, 20, 27, 42]}
        np.testing.assert_allclose(1 / np.sqrt(widths[case.open_ids[15:]]), expected[case.opened])
        return ("original", "transported"), dict(
            dimension=100,
            open_condition_inf=2e10,
            open_identity_error=1e-23,
            transported_flux_change=0,
        )

    def threshold(moved):
        assert moved == "transported"
        return 1j, (2.0, 3.0)

    monkeypatch.setattr(pilot.interior_basis, "make", make)
    monkeypatch.setattr(pilot.interior_integrals, "elements", elements)
    monkeypatch.setattr(pilot.interior_basis, "contract", contract)
    monkeypatch.setattr(pilot.interior_study, "evaluate", evaluate)
    monkeypatch.setattr(pilot.fb, "threshold", threshold)
    pilot.main(["--out", str(tmp_path)])
    assert (
        integrations
        == contractions
        == [(size, r) for size in (18, 20) for r in range(36, 46 if size == 18 else 48, 2)]
    )
    with (tmp_path / "pilot.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 17
    assert all((r["j0_p_kev_b"], r["j0_n_kev_b"]) == ("2.0", "3.0") for r in rows)


def test_archive_domains_dimensions_and_thresholds():
    with DATA.open() as f:
        rows = list(csv.DictReader(f))
    samples = {(int(r["opened"]), int(r["radius"])): r for r in rows}
    assert len(rows) == len(samples) == 17
    assert set(samples) == {
        (k, r) for k in (18, 19, 20) for r in range(36, 48, 2) if (k, r) != (18, 46)
    }
    for (opened, radius), row in samples.items():
        assert row["grid"] == ("legacy" if opened == 18 else "extended")
        case = pilot.Pilot(row["grid"], radius, opened)
        assert tuple(int(row[k]) for k in ("J", "nd", "nt", "compact", "nodes", "closed")) == (
            0,
            6,
            3,
            128,
            32,
            6,
        )
        assert list(map(int, row["open_indices"].split())) == case.open_ids
        assert row["closed_indices"] == "0 2 4 5 6 8"
        # Symmetric D-D pairs and both sets of trimer excitations.
        excited = (12 * 13 // 2 - 1) + 2 * (4 * 3**2 - 1)
        assert int(row["dimension"]) == 3 * opened + 6 * excited + 2 * 128
        assert 1 <= float(row["open_condition_inf"]) < math.inf
        assert 0 <= float(row["open_identity_error"]) < 1e-10
        assert 0 <= float(row["transported_flux_change"]) < 1e-7
        for key in ("j0_p_kev_b", "j0_n_kev_b"):
            assert 0 < float(row[key]) < math.inf
    # Compare against independent runs for a common radius. The legacy
    # untransformed solve printed six decimal places.
    for opened, reference in (
        (18, [15.836918, 24.653263]),
        (19, [15.665663528, 25.837573800]),
        (20, [15.698279948, 25.823127998]),
    ):
        r = samples[opened, 42]
        values = [float(r[k]) for k in ("j0_p_kev_b", "j0_n_kev_b")]
        assert values == pytest.approx(reference, abs=1e-6, rel=0)
