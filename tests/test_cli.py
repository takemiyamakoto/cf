"""Check that the user-facing commands produce usable files."""

import csv
import json

import numpy as np
import pytest
from ase.io import write

from cf.cli import main
from cf.crystals import catalog


def test_catalog(capsys):
    main(["catalog"])
    items = json.loads(capsys.readouterr().out)
    assert len(items) == 10
    assert all(x["shells"][0]["pairs_per_cell"] > 0 for x in items)


def test_cif_trace(tmp_path):
    source = tmp_path / "cubic.cif"
    write(source, catalog()["TiD2"].atoms)
    with pytest.raises(SystemExit):
        main(["trace", "--cif", str(source)])
    main(
        [
            "trace",
            "--cif",
            str(source),
            "--quantum-mev",
            "100",
            "--levels",
            "8",
            "--arrays",
            "--gap",
            "0",
            "--cycles",
            "1",
            "--ringdown",
            "0",
            "--coupling",
            "0",
            "--out",
            str(tmp_path),
        ]
    )
    summary = json.loads((tmp_path / "trace.json").read_text())
    assert summary["distance_a"] == pytest.approx(2.22)
    assert summary["metrics"]["log10_gain"] is None
    with (tmp_path / "history.csv").open() as stream:
        data = list(csv.DictReader(stream))
    assert len(data) == 97
    with np.load(tmp_path / "wavefunctions.npz", allow_pickle=False) as a:
        assert a["u"].shape == (8, len(a["x_a"]))
        assert np.trace(a["final_rho"]) == pytest.approx(1.0)


def test_plan(tmp_path):
    plan = tmp_path / "plan.json"
    plan.write_text(
        json.dumps(
            dict(
                materials=["TiD2"],
                levels=8,
                phases_deg=[0.0],
                screening_a=[0.4],
                strains=[0.0],
                steps_per_cycle=16,
            )
        )
    )
    main(["scan", "--plan", str(plan), "--out", str(tmp_path)])
    assert json.loads((tmp_path / "summary.json").read_text())["driven_rows"] == 1
    plan.write_text('{"misspelled":42}')
    with pytest.raises(SystemExit):
        main(["scan", "--plan", str(plan), "--out", str(tmp_path)])


def test_frozen_cli(tmp_path, monkeypatch):
    from cf import frozen

    def fake_point(a, d, k, cut, smear, multigrid):
        return dict(
            lattice_a=a,
            k_grid=k,
            cutoff_ha=cut,
            smear_ev=smear,
            multigrid=multigrid,
            displacement_a=d,
            free_energy_ev=d * d,
            mesh=[25] * 3,
            pyscf="mock",
        )

    monkeypatch.setattr(frozen, "point", fake_point)
    main(["frozen", "--out", str(tmp_path), "--richardson", "--multigrid"])
    result = json.loads((tmp_path / "phonon.json").read_text())
    assert result["curvature_ev_a2"] == pytest.approx(2.0)
    assert len(result["points"]) == 3
