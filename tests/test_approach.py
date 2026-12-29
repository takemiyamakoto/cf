"""Geometry, force projection and input fidelity for constrained electronic paths."""

from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pytest

from cf import approach, qe
from cf.crystals import shells

DATA = Path(__file__).resolve().parents[1] / "results/nonlinear"


def test_orbits_exhaust_the_nearest_shell():
    cells = qe.structure_set(qe.Plan())
    assert sum(len(list(approach.orbits(c))) for c in cells) == 13
    for c in cells:
        orbits = list(approach.orbits(c))
        nearest = shells(c)[0]
        assert sum(n for _, n in orbits) == nearest.pairs_per_cell
        for (i, j), _ in orbits:
            assert c.atoms.get_distance(i, j) == pytest.approx(nearest.distance_a)
        if c.name == "TiD2_v2_1":
            assert orbits == [((4, 5), 4), ((4, 8), 8), ((8, 9), 2)]
        if c.name == "TiD2_v2_2":
            assert orbits == [((4, 7), 4), ((6, 7), 8)]


def test_symmetric_path_geometry():
    count = 0
    for name, c, strain, pair, m in approach.paths():
        count += 1
        start = c.atoms.positions.copy()
        i, j = pair
        d = c.atoms.get_distance(i, j)
        for r in approach.radii(d):
            new = approach.move(c, pair, r)
            assert new.get_distance(i, j) == pytest.approx(r)
            assert new.get_volume() == pytest.approx(c.atoms.get_volume())
            np.testing.assert_allclose(
                new.positions[[i, j]].sum(0), start[[i, j]].sum(0), atol=1e-10
            )
            diff = new.positions - start
            diff[[i, j]] = 0.0
            assert not diff.any()
        np.testing.assert_array_equal(start, c.atoms.positions)
    assert count == 39


def test_input_validation(tmp_path):
    name, c, s, bond, count = next(approach.paths())
    for r, pair in ((0.0, bond), (np.nan, bond), (1.0, (1, 2)), (1.0, (4, 4))):
        with pytest.raises(ValueError):
            approach.move(c, pair, r)
    pseudo = tmp_path / "pseudo"
    pseudo.mkdir()
    folders = approach.prepare(c, bond, 2, tmp_path / "path", pseudo)
    assert len(folders) == 13
    assert "tprnfor=.true." in (folders[0] / "pw.in").read_text()
    assert (folders[0] / "pw.in").read_text().endswith("2 2 2 1 1 1\n")
    with pytest.raises(ValueError, match="mismatched"):
        approach.prepare(c, bond, 4, tmp_path / "path", pseudo)


def test_force_sign_units_and_frozen_input():
    from io import BytesIO
    from xml.etree.ElementTree import parse

    name, c, strain, bond, count = next(p for p in approach.paths() if p[1].name == "TiD2")
    with ZipFile(DATA / "paths" / name / "pw.zip") as z:
        rec = approach.surface(c, bond, strain, count, 2, z.read)
        xml = z.read("01/cf.xml")
        with pytest.raises(ValueError):
            qe.parse_xml(BytesIO(xml))
        with pytest.raises(ValueError):
            approach.read_point(xml, c, bond, rec["reference_a"], 2)
    points = rec["points"]
    # First two D sites are along +z. Compare to the direct XML force in Ha/bohr.
    force = np.array(parse(BytesIO(xml)).findtext("output/forces").split(), float).reshape(-1, 3)
    assert points[1]["gradient_ev_a"] == pytest.approx(
        (force[4, 2] - force[5, 2]) * 0.5 * 51.422067, rel=1e-6
    )
    assert points[1]["gradient_ev_a"] < 0
    # Independent centered difference from the ±0.14 Å energies.
    curvature = (points[1]["delta_ev"] + points[-2]["delta_ev"]) / 0.14**2
    assert (points[-2]["gradient_ev_a"] - points[1]["gradient_ev_a"]) / 0.28 == pytest.approx(
        curvature, rel=0.05
    )
