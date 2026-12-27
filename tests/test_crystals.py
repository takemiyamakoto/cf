"""Analytic coordination counts and independent periodic-image checks."""

from itertools import product
from math import comb, sqrt

import numpy as np
import pytest
from ase import Atoms
from ase.io import write

from cf.crystals import D_MASS_U, Crystal, catalog, shells, vacancy_orderings


@pytest.fixture(scope="module")
def cells():
    return catalog()


def test_fcc_coordination_and_inclusive_cutoff(cells):
    c = cells["PdD"]
    a = c.atoms.cell[0, 0]
    assert c.deuteron_count == 4
    assert c.density_d_m3 == pytest.approx(4e30 / a**3)
    assert shells(c, a / sqrt(2) - 1e-5) == []
    first, second = shells(c, cutoff_a=a)
    assert first.distance_a == pytest.approx(a / sqrt(2))
    assert first.pairs_per_cell == 4 * 12 / 2
    assert second.distance_a == pytest.approx(a)
    assert second.pairs_per_cell == 4 * 6 / 2
    assert all(b.i == b.j and b.shift != (0, 0, 0) for b in second.bonds)


def test_simple_cubic_and_tetragonal_coordination(cells):
    c = cells["TiD2"]
    a = c.atoms.cell[0, 0]
    sc = shells(c)
    np.testing.assert_allclose([s.distance_a for s in sc], a * np.sqrt([1, 2, 3]) / 2)
    assert [s.pairs_per_cell for s in sc] == [24, 48, 32]
    axial, basal = shells(cells["TiD2_tet"], 3)
    assert (axial.distance_a, basal.distance_a) == pytest.approx((4.39 / 2, 4.46 / 2))
    assert (axial.pairs_per_cell, basal.pairs_per_cell) == (8, 16)


def test_catalog_order_and_bond_vectors(cells):
    assert cells["PdD075"].deuteron_count == 3
    assert cells["ZrD15"].deuteron_count == 6
    for key, crystal in cells.items():
        atoms = crystal.atoms
        assert key == crystal.name
        assert np.all(atoms.get_masses()[atoms.numbers == 1] == D_MASS_U)
        for shell in shells(crystal):
            assert len(shell.bonds) == len(set(shell.bonds)) == shell.pairs_per_cell
            for b in shell.bonds:
                assert atoms.numbers[b.i] == atoms.numbers[b.j] == 1
                vector = atoms.positions[b.j] - atoms.positions[b.i] + b.shift @ atoms.cell.array
                np.testing.assert_allclose(vector, b.vector_a, atol=1e-10)
                assert np.linalg.norm(vector) == pytest.approx(shell.distance_a)


def test_nonorthogonal_one_atom_cell():
    lattice = np.array([[2, 0, 0], [-1, sqrt(3), 0], [0.2, 0.1, 3]])
    c = Crystal("skew", Atoms("H", pbc=True, cell=lattice), 50)
    expected = sorted(
        np.linalg.norm(shift @ lattice)
        for shift in product(range(-4, 5), repeat=3)
        if shift > (0, 0, 0) and np.linalg.norm(shift @ lattice) <= 4.2
    )
    actual = [s.distance_a for s in shells(c) for _ in s.bonds]
    np.testing.assert_allclose(actual, expected)


def test_supercell_invariance(cells):
    parent = cells["PdD075"]
    big = Crystal("repeated", parent.atoms.repeat((2, 3, 1)), parent.quantum_mev)
    assert big.density_d_m3 == pytest.approx(parent.density_d_m3)
    for p, b in zip(shells(parent), shells(big), strict=True):
        assert p.distance_a == pytest.approx(b.distance_a)
        assert b.pairs_per_cell == 6 * p.pairs_per_cell


def test_linear_strain_and_copy(cells):
    c = cells["YD2"]
    s = c.strained(-0.02)
    assert s.density_d_m3 == pytest.approx(c.density_d_m3 / 0.98**3)
    assert shells(s)[0].distance_a == pytest.approx(shells(c)[0].distance_a * 0.98)
    assert s.quantum_mev == c.quantum_mev
    for strain in [-1.0, np.nan, np.inf]:
        with pytest.raises(ValueError):
            c.strained(strain)


def test_cif_and_partial_occupancies(cells, tmp_path):
    p = tmp_path / "model.cif"
    write(p, cells["TiD2_tet"].atoms)
    c = Crystal.from_cif(p, name="custom", quantum_mev=101)
    assert c.deuteron_count == 8
    assert shells(c)[0].distance_a == pytest.approx(4.39 / 2)
    p.write_text(
        """data_occupancy
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Pd 0 0 0 1
D 0.5 0.5 0.5 0.8
"""
    )
    with pytest.raises(ValueError, match="partial occupancies"):
        Crystal.from_cif(p, name="partial", quantum_mev=40)
    p.write_text(p.read_text().replace("0.8", "1.0"))
    full = Crystal.from_cif(p, name="full", quantum_mev=40)
    assert full.deuteron_count == 1
    assert full.atoms.get_masses()[-1] == pytest.approx(D_MASS_U)


def test_invalid_inputs():
    a = Atoms("H", pbc=True, cell=[2, 2, 2])
    for name, atoms, energy in [
        ("../hidden", a, 1),
        ("zero", a, 0),
        ("nan", a, float("nan")),
        ("slab", Atoms("H", pbc=[True, True, False], cell=[2, 2, 2]), 1),
        ("empty", Atoms("Y", pbc=True, cell=[2, 2, 2]), 1),
        ("duplicate", Atoms("HH", [(0, 0, 0), (2, 0, 0)], pbc=True, cell=[2, 2, 2]), 1),
    ]:
        with pytest.raises(ValueError):
            Crystal(name, atoms, energy)
    with pytest.raises(ValueError):
        shells(Crystal("valid", a, 1), cutoff_a=0)


def test_vacancy_orbits(cells):
    cubic = cells["TiD2"]
    rows = vacancy_orderings(cubic, 2)
    assert [row.multiplicity for row in rows] == [12, 12, 4]
    assert [row.removed for row in rows] == [(4, 5), (4, 7), (4, 11)]
    assert [shells(row.crystal)[0].pairs_per_cell for row in rows] == [14, 12, 12]
    assert len({row.crystal.name for row in rows}) == len(rows)
    assert all(row.crystal.deuteron_count == 6 for row in rows)
    assert cubic.deuteron_count == 8
    tetragonal = vacancy_orderings(cells["TiD2_tet"], 2)
    assert len(tetragonal) == 5
    assert sum(row.multiplicity for row in tetragonal) == comb(8, 2)
    assert vacancy_orderings(cubic, 0)[0].crystal is cubic
    with pytest.raises(ValueError, match="Too many"):
        vacancy_orderings(cubic, 2, max_patterns=27)
    with pytest.raises(ValueError, match="retain at least one"):
        vacancy_orderings(cubic, 8)
