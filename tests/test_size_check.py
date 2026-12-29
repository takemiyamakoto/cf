"""Single-pair finite-size and mesh-folding checks, including the published inputs."""

import csv
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np
import pytest

from cf import approach, qe, size_check

ROOT = Path(__file__).resolve().parents[1] / "results" / "nonlinear"


@pytest.mark.parametrize("name", size_check.NAMES)
def test_only_one_pair_moves(name):
    bond = size_check.BOND
    cases = list(size_check.geometries(name))
    assert len(cases) == 4
    for base, double, tag, r, _ in cases:
        n = len(base.atoms)
        a = approach.move(double, bond, r)
        np.testing.assert_allclose(a.positions[n:], base.atoms.positions + base.atoms.cell[2])
        assert a.get_distance(*bond) == pytest.approx(r)
        movable = np.flatnonzero(
            np.linalg.norm(a.positions - double.atoms.positions, axis=1) > 1e-9
        )
        np.testing.assert_array_equal(movable, [] if tag == "reference" else bond)
        assert size_check.deck(double, r).endswith("K_POINTS automatic\n2 2 1 1 1 1\n")
        np.testing.assert_allclose(a.cell.array, np.diag([1, 1, 2]) @ base.atoms.cell.array)


def test_archive_reproduces_published_comparison():
    rows = size_check.compare(ROOT / "paths", ROOT / "size" / "pw.zip")
    with (ROOT / "size" / "comparison.csv").open(newline="") as stream:
        table = list(csv.DictReader(stream))
    assert len(rows) == len(table) == 8
    refs = {}
    for rec, parsed in zip(rows, table, strict=True):
        for field, value in rec.items():
            if isinstance(value, str):
                assert parsed[field] == value
            else:
                assert float(parsed[field]) == pytest.approx(value, abs=1e-9, rel=1e-9)
        assert max(rec["cell_scf_error_ha"], rec["double_scf_error_ha"]) < 5e-8
        assert abs(rec["reference_mismatch_ev"]) < 1e-3
        if rec["point"] == "reference":
            refs[rec["material"]] = rec
            assert rec["cell_delta_ev"] == rec["double_delta_ev"] == 0
        ref = refs[rec["material"]]
        # Each lattice has one displaced pair. Count the full energy change in both.
        change = (
            rec["double_energy_ha"]
            - rec["cell_energy_ha"]
            - ref["double_energy_ha"]
            + ref["cell_energy_ha"]
        ) * qe.HA_EV
        assert rec["change_ev"] == pytest.approx(change, abs=1e-10)
        assert rec["change_slope_ev_a"] == pytest.approx(
            rec["double_slope_ev_a"] - rec["cell_slope_ev_a"]
        )


def test_force_projection():
    """Check the sign, units and half-displacements from the raw force vectors."""
    axes = {"PdD": np.array([0, -1, -1]) / np.sqrt(2), "TiD2": np.array([0, 0, 1])}
    with (
        ZipFile(ROOT / "size" / "pw.zip") as raw,
        (ROOT / "size" / "comparison.csv").open() as data,
    ):
        for row in csv.DictReader(data):
            key = f"{row['material']}/{row['point']}/cf.xml"
            xml = ElementTree.fromstring(raw.read(key))
            forces = np.fromstring(xml.findtext("output/forces"), sep=" ").reshape(-1, 3)
            directional = forces @ axes[row["material"]]
            slope = (directional[4] - directional[5]) * (qe.HA_EV / qe.BOHR_A) / 2
            assert float(row["double_slope_ev_a"]) == pytest.approx(slope, abs=1e-9)


def test_replay_rejects_modified_mesh(tmp_path):
    changed = tmp_path / "bad.zip"
    with ZipFile(ROOT / "size" / "pw.zip") as original, ZipFile(changed, "w") as other:
        key = "PdD/reference/pw.in"
        other.writestr(key, original.read(key).replace(b"2 2 1 1 1 1", b"2 2 2 1 1 1"))
    with pytest.raises(ValueError, match="mismatched calculation"):
        size_check.compare(ROOT / "paths", changed)
