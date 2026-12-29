"""The archived molecular comparison can be checked without QE and PySCF."""

import json
from pathlib import Path

import numpy as np
import pytest

from cf import hydrogen_check as h2
from cf import qe

ARCHIVE = Path(__file__).resolve().parents[1] / "results" / "nonlinear" / "molecule"


def test_offsets_relative_and_signed():
    def entries(ae, pp):
        return dict(all_electron=dict(energy_ha=ae), plane_wave=dict(energy_ha=pp))

    for shift, bias in ((0, 0), (1.8, -12)):
        cells = [entries(shift + 2, bias + 3), entries(shift - 1, bias - 1)]
        np.testing.assert_allclose(h2.offsets(cells), [-qe.HA_EV, 0])
    with pytest.raises(ValueError):
        h2.offsets([entries(np.nan, 0)])


def test_hydrogen_reference():
    rows = json.loads((ARCHIVE / "check.json").read_text())["samples"]
    shift = h2.correction(ARCHIVE)
    assert shift(0.10) < -1
    assert shift(0.20) < 0
    for row in rows:
        assert row["plane_wave"]["scf_error_ha"] <= 5e-11
        assert row["all_electron"]["min_overlap_eigenvalue"] > 1e-9
        assert row["all_electron"]["basis"] == "unc-cc-pv5z"
        assert row["all_electron"]["grid_level"] == 5
        assert shift(row["r_a"]) == pytest.approx(row["delta_ev"], abs=1e-10)


def test_correction_is_local_and_shape_preserving():
    delta = h2.correction(ARCHIVE)
    assert delta(0.0) == delta(0.1) and delta(1.5) == delta(10.0) == 0
    np.testing.assert_array_equal(delta([0.0, 0.1, 1.5, 1.8], 1), 0)
    for left, right in zip(h2.RADII_A, h2.RADII_A[1:]):
        grid = np.linspace(left, right, 100)
        values = delta(grid)
        assert values.min() >= min(delta(left), delta(right)) - 1e-12
        assert values.max() <= max(delta(left), delta(right)) + 1e-12
        x = (left + right) / 2
        finite = (delta(x + 1e-6) - delta(x - 1e-6)) / 2e-6
        assert finite == pytest.approx(delta(x, 1), abs=1e-7)
    for bad in (np.nan, np.inf, -1e-2):
        with pytest.raises(ValueError):
            delta(bad)
    with pytest.raises(ValueError):
        delta(0.2, 2)


def test_reject_swapped_or_stale_reference(tmp_path):
    data = json.loads((ARCHIVE / "check.json").read_text())
    path = tmp_path / "check.json"
    settings = data["samples"][0]["plane_wave"]
    settings["nuclear_ha"] *= 0.5
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="settings"):
        h2.correction(tmp_path)
    settings["nuclear_ha"] *= 2
    data["samples"][0]["delta_ev"] += 0.1
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="inconsistent"):
        h2.correction(tmp_path)
    data["samples"].reverse()
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="unexpected"):
        h2.correction(tmp_path)


def test_isolated_box():
    txt = h2.pw_input(0.20)
    assert qe.upf("H") in txt and "assume_isolated='mt'" in txt
    assert "K_POINTS gamma" in txt and "occupations='fixed'" in txt
    assert "H 4.500000 4.500000 4.400000\nH 4.500000 4.500000 4.600000" in txt


def test_incomplete_pw_input(tmp_path):
    xml = tmp_path / "unconverged.xml"
    xml.write_text("<espresso><exit_status>1</exit_status></espresso>")
    with pytest.raises(ValueError, match="unconverged"):
        h2.read_pw(xml, 0.20, 9.0, 56)


def test_convergence_variants():
    original = json.loads((ARCHIVE / "check.json").read_text())["samples"]
    controls = json.loads((ARCHIVE / "convergence.json").read_text())
    assert [row["r_a"] for row in controls] == [0.10, 0.20, 1.50]
    reference = {row["r_a"]: row for row in original}
    for row in controls:
        assert row["finer_grid"]["grid_level"] == 6
        assert row["smaller_basis"]["basis"] == "unc-cc-pvqz"
        assert row["higher_cutoff"]["cutoff_ry"] == 84
        assert row["larger_box"]["cube_side_a"] == 10.5
        for key in ("higher_cutoff", "larger_box"):
            assert row[key]["nuclear_ha"] == pytest.approx(qe.BOHR_A / row["r_a"], rel=1e-7)
        for variant, base in (
            ("higher_cutoff", "plane_wave"),
            ("larger_box", "plane_wave"),
            ("smaller_basis", "all_electron"),
            ("finer_grid", "all_electron"),
        ):
            original_offset = (
                reference[row["r_a"]][base]["energy_ha"] - reference[1.50][base]["energy_ha"]
            )
            varied_offset = row[variant]["energy_ha"] - controls[-1][variant]["energy_ha"]
            assert abs(varied_offset - original_offset) * qe.HA_EV < 0.01
