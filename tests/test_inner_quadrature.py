"""Grid refinement and continuation checks without production-size SCF solves."""

import copy
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cf import inner_dft as dft
from cf import inner_quadrature as quad

ROOT = Path(__file__).resolve().parents[1] / "results" / "inner"


@pytest.fixture(scope="module")
def task():
    return next(dft.selections("periodic"))


def test_choices_and_geometry_inventory(tmp_path, capsys):
    assert tuple(quad.GRIDS)[0] == "fine"
    assert quad.GRIDS["fine"] == dft.FINE_GRID
    levels = np.array([dft.BASE_GRID, *quad.GRIDS.values()])
    assert levels.shape == (4, 3, 2)
    assert np.all(np.diff(levels, axis=0) > 0)
    args = ["--list", "--out", str(tmp_path)]
    quad.main(args)
    names = capsys.readouterr().out.splitlines()
    assert len(set(names)) == 39
    assert len({name.rsplit("_", 2)[0] for name in names}) == 10
    assert not list(tmp_path.iterdir())
    for extra in (["--jobs", "0"], ["--name", "other"], ["--name", names[0]] * 2):
        with pytest.raises(SystemExit):
            quad.main(args + extra)


def test_positive_lebedev_rules():
    pytest.importorskip("pyscf")
    from pyscf.dft.LebedevGrid import MakeAngularGrid

    for grid in (dft.BASE_GRID, *quad.GRIDS.values()):
        for _, n in grid:
            w = MakeAngularGrid(n)[:, -1]
            assert len(w) == n and min(w) > 0
            assert sum(w) == pytest.approx(1.0, abs=1e-13)


def test_cached_matrices_fail_closed(task, tmp_path):
    root = tmp_path / task[0]
    root.mkdir()
    delta = np.zeros((len(dft.RADII), 2, 2))
    vals = np.eye(2), np.eye(2), delta
    factor = np.ones((4, 3))
    meta = dict(nao=2, fit_rank=4)

    def load():
        np.savez(root / "matrix.npz", *vals)
        np.save(root / "fit.npy", factor)
        return quad.matrices(task, meta, tmp_path)

    v, f = load()
    np.testing.assert_array_equal(v[0], vals[0])
    np.testing.assert_array_equal(f, factor)
    assert not f.flags.writeable
    del f
    delta[3, 0, 1] = 2
    with pytest.raises(ValueError, match="asymmetric"):
        load()
    delta.fill(0)
    delta[0, 0, 0] = 1
    with pytest.raises(ValueError, match="united-center"):
        load()
    delta.fill(0)
    for factor in (np.ones((4, 4)), np.full((4, 3), np.nan), np.ones((4, 3), complex)):
        with pytest.raises(ValueError, match="shape"):
            load()


def test_sparse_validation_and_three_full_solves(task, tmp_path, monkeypatch):
    base, digest = quad._source(task, ROOT)
    matrices = np.eye(2), np.eye(2), np.arange(len(dft.RADII))
    monkeypatch.setattr(quad, "matrices", lambda *a: (matrices, object()))
    calls = []

    def solve(
        t, values, factors, *, fields, radii=dft.RADII, seeds=None, quadrature=None, fine=False
    ):
        assert t == task
        step = len(calls)
        if step:
            assert fine and quadrature == tuple(quad.GRIDS.values())[step - 1]
            assert radii == dft.RADII
            assert list(seeds) == list(calls[-1])
            assert all(v == step for v in seeds.values())
        else:
            assert not fine and seeds is None and radii == (0, 0.2)
        ix = [dft.RADII.index(r) for r in radii]
        np.testing.assert_array_equal(values[2], ix)
        fields.update(dict.fromkeys(radii, step + 1))
        calls.append(radii)
        data = copy.deepcopy(base)
        data.update(fine=fine, points=[data["points"][i] for i in ix])
        return data

    monkeypatch.setattr(dft, "path", solve)
    quad.refine(task, ROOT, None, tmp_path)
    assert len(calls) == 4
    for level in quad.GRIDS:
        dest = tmp_path / level / "periodic" / (task[0] + ".json")
        result = json.loads(dest.read_bytes())
        assert result["quadrature"] == quad._metadata(level, digest)
        assert result["base_errors_ev"] == [0, 0]
        assert len(result["points"]) == 17
    quad.refine(task, ROOT, None, tmp_path)
    assert len(calls) == 4
    result["quadrature"]["grid"][0][0] += 1
    dest.write_text(json.dumps(result))
    with pytest.raises(ValueError, match="mismatched"):
        quad.refine(task, ROOT, None, tmp_path)
    # Preserve all bookkeeping identities but change one absolute energy.
    calls.clear()
    wrong = copy.deepcopy(base)
    p = wrong["points"][dft.RADII.index(0.2)]
    p["electronic_free_ha"] += 0.0001
    p["one_body_ha"] += 0.0001
    p["finite_ha"] += 0.0001
    with pytest.raises(ArithmeticError, match="replay mismatch"):
        quad._check_cache(task, wrong, matrices, object())


def test_scf_continuation_still_solves_every_point(task, monkeypatch):
    pytest.importorskip("pyscf")
    calls = []
    grid = quad.GRIDS["finest"]

    class Solver:
        w = [1.0]
        min_overlap = 1.0

        def __init__(self, *args, **kw):
            assert kw["quadrature"] == grid

        def solve(self, h, guess):
            calls.append(float(guess.item()))
            if len(calls) == 3:
                raise ArithmeticError("SCF unconverged")
            return {"electronic_free_ha": h.item()}, np.array([[10.0 + len(calls)]])

    monkeypatch.setattr(dft, "Electronic", Solver)
    monkeypatch.setattr(dft, "setup", lambda *a, **kw: (SimpleNamespace(nao=1), None, None))
    monkeypatch.setattr(dft, "ion_energy", lambda *a: -1.0)
    radii = (0, 0.01, 0.1, 0.2)
    values = np.eye(1), np.eye(1), np.arange(4)[:, None, None]
    seeds = {0: np.ones((1, 1)), 0.01: np.array([[2.0]]), 0.1: np.array([[5.0]])}
    fields = {}
    result = dft.path(
        task, values, np.eye(1), radii=radii, seeds=seeds, fields=fields, quadrature=grid
    )
    assert [p["finite_ha"] for p in result["points"]] == list(range(4))
    # Transfer the previous quadrature correction, retry from the previous
    # separation on failure, and use that same fallback where a seed is absent.
    assert calls == [1, 12, 15, 12, 14]
    assert [f.item() for f in fields.values()] == [11, 12, 14, 15]
