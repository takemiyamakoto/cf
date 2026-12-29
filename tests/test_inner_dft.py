"""Analytic limits, electron count and native PySCF comparisons."""

import math

import numpy as np
import pytest

from cf import inner_dft as model


def test_half_occupied_band_and_free_energy_derivative():
    levels = np.array([-2.0, -0.5, 0.0, 0.5, 2.0])

    def free(e):
        n, entropy, mu = model._fill(e, 5, 0.1)
        return n @ e - 0.1 * entropy

    occ, s, mu = model._fill(levels, 5, 0.1)
    assert occ.sum() == pytest.approx(5)
    assert mu == pytest.approx(0.0, abs=1e-13)
    assert occ[2] == pytest.approx(1.0)
    assert s >= 2 * math.log(2)
    for i in range(len(levels)):
        step = np.eye(len(levels))[i] * 1e-5
        assert (free(levels + step) - free(levels - step)) / 2e-5 == pytest.approx(occ[i], abs=1e-8)


def test_grid_choices_and_driver(capsys, tmp_path):
    assert len(list(model.selections("periodic"))) == 39
    assert [
        len(list(model.selections(t))) for t in ("grid", "basis", "radial", "corner", "native")
    ] == [
        2,
        2,
        2,
        1,
        1,
    ]
    assert len(model.RADII) == 17 and model.RADII[:2] == (0, 1e-8)
    model.main(["--out", str(tmp_path), "--list", "--mode", "corner"])
    assert capsys.readouterr().out.strip() == "PdD_+0.0000_4-5"
    assert not list(tmp_path.iterdir())
    with pytest.raises(SystemExit):
        model.main(["--out", str(tmp_path), "--list", "--name", "missing"])


@pytest.mark.parametrize("index", [1, 2, 4, 6])
def test_ewald_and_nuclear_charges(index):
    pytest.importorskip("pyscf")
    from pyscf import lib

    task = list(model.selections("periodic"))[index]
    cell, axis, fit = model.setup(task)
    assert "He" not in cell._pseudo
    assert cell.atom_charges()[-1] == 2
    assert cell.nelectron == sum(cell.atom_charges())
    assert np.linalg.norm(axis) == pytest.approx(1.0)
    assert model.ion_energy(cell, axis, 0.0) == pytest.approx(cell.ewald(), abs=2e-9)
    assert model.ion_energy(cell, axis, 1e-8) == pytest.approx(cell.ewald(), abs=2e-9)
    for r in [0.001, 0.1, 0.2, 0.4]:
        src = model.split(cell, axis, r)
        assert src.atom_charges()[-3:].tolist() == [0, 1, 1]
        assert np.sum(src.atom_charges()) == cell.nelectron
        ref = src.ewald() - lib.param.BOHR / r
        assert model.ion_energy(cell, axis, r) == pytest.approx(ref, abs=1.0e-8)
        assert model.ion_energy(cell, -axis, r) == pytest.approx(ref, abs=1.0e-8)
    with pytest.raises(ValueError):
        model.ion_energy(cell, axis, -0.1)


def test_periodic_gaussian_matrix_against_two_sources():
    pytest.importorskip("pyscf")
    from pyscf.pbc import df, gto

    charge = gto.M(
        a=4.1 * np.eye(3),
        atom=[("He", [1.1, 2.0, 2.5])],
        unit="A",
        precision=1e-8,
        basis={"He": [[0, [0.42, 1.0]], [0, [2.0, 1.0]], [0, [120.0, 1.0]], [1, [1.0, 1.0]]]},
        ke_cutoff=70,
        verbose=0,
    )
    axis = np.array([1.0, 2.0, -3.0]) / np.sqrt(14)
    sep = [0.0, 1.0e-8, 0.001, 0.1, 0.2, 0.4]
    h = model.changes(charge, axis, sep)
    assert np.max(abs(h[0])) < 1.0e-10
    np.testing.assert_allclose(h, model.changes(charge, -axis, sep), atol=2e-10)
    base = df.GDF(charge).get_nuc(np.zeros(3))
    for j in (2, 3, 4, 5):
        src = model.split(charge, axis, sep[j])
        native = df.GDF(src).get_nuc(np.zeros(3))
        np.testing.assert_allclose(h[j] + base, native, atol=2.0e-7, rtol=1.0e-7)


def test_explicit_gamma_grid_batches_preserve_order_and_layout(monkeypatch):
    pytest.importorskip("pyscf")
    from pyscf.pbc import dft

    class Cell:
        nelectron = 2
        max_memory = 2200

        def copy(self, *, deep):
            assert not deep
            return Cell()

        def atom_symbol(self, _):
            return "Pd"

    class Grid:
        def __init__(self, cell):
            self.cell = cell

        def build(self):
            self.coords = np.arange(24, dtype=float).reshape(8, 3)
            self.weights = np.array([1.0, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0])

    calls = []

    def evaluate(cell, coords, *, deriv, kpt):
        assert deriv == 1
        calls.append(len(coords))
        a = np.arange(12).reshape(4, 3, 1) + coords[:, 0]
        if np.any(kpt):
            a = a + 1e-12j
        return a.transpose(0, 2, 1)

    monkeypatch.setattr(dft.gen_grid, "BeckeGrids", Grid)
    monkeypatch.setattr(dft.numint, "eval_ao", evaluate)
    monkeypatch.setattr(model, "_AO_BLOCK", 3)
    cell = Cell()
    args = (cell, np.eye(3), np.zeros((1, 6)))
    original = model.Electronic(*args, fine=True)
    for gamma in (None, np.zeros(3)):
        tiled = model.Electronic(*args, kpoint=gamma, quadrature=model.FINE_GRID)
        assert tiled.ao.flags.c_contiguous
        assert tiled.grids.cell.max_memory == 128
        np.testing.assert_array_equal(tiled.ao, original.ao)
        np.testing.assert_array_equal(tiled.w, original.w)
    corner = model.Electronic(*args, kpoint=np.ones(3), quadrature=model.FINE_GRID)
    np.testing.assert_array_equal(corner.ao, original.ao)
    assert not np.iscomplexobj(corner.ao)
    assert calls == [7, 3, 3, 1, 3, 3, 1, 7]
    assert cell.max_memory == 2200 and original.ao[0].flags.f_contiguous
    assert corner.grids.cell is original.grids.cell is cell

    def complex_values(*args, **kwargs):
        return evaluate(*args, **kwargs) + 1e-6j

    monkeypatch.setattr(dft.numint, "eval_ao", complex_values)
    with pytest.raises(ArithmeticError, match="non-real orbitals"):
        model.Electronic(*args, quadrature=model.FINE_GRID)
