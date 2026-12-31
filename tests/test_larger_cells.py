import numpy as np
import pytest
from ase.calculators.emt import EMT

from cf.search import cells, larger, larger_run
from cf.search.cells import EV_A3_GPA, Point
from cf.search.larger import Larger, doubled, folded, rebuilt
from cf.search.larger_report import Balance
from cf.search.relax import Rods, relax


def emt(atoms):
    atoms = atoms.copy()
    atoms.calc = EMT()
    return atoms.get_potential_energy(), atoms.get_forces(), atoms.get_stress(voigt=False)


def sample():
    return Larger(("Pd", "Pd"), 0.9, 40.0, 1.7, ((0.45, 0.1, 0.2), (0.1, 0.45, 0.75)))


def test_doubled_cell_is_two_copies_of_the_one_metal_cell():
    for p in (Point("Y", 0.35, 15.4, 2.18, 0.5, 0.02, 0.25), Point("", 0.35, 3.2, 1.86)):
        small, big = p.atoms(), doubled(p).atoms()
        assert big.get_volume() == pytest.approx(2 * small.get_volume())
        assert cells.allowed(p) and larger.allowed(doubled(p))
        # Every atom of the larger cell lies on a site of the one-metal crystal.
        for atom in big:
            sites = small.positions[small.numbers == atom.number]
            offset = np.linalg.solve(small.cell.array.T, (atom.position - sites).T).T
            assert np.abs(offset - offset.round()).max(axis=1).min() < 1e-8


def test_folded_points_are_the_primitive_mesh():
    n, p = 4, Point("Ti", 0.35, 12.3, 2.2, 0.5, 0.0, 0.25)
    small, big = p.atoms().cell.reciprocal().array, doubled(p).atoms().cell
    grid = (np.array(list(np.ndindex(n, n, n))) + 0.5) / n @ small
    lines = folded(n).splitlines()[2:]
    points = np.array([list(map(float, line.split()[:3])) for line in lines])
    inside = grid @ big.array.T % 1
    gap = np.abs(inside[:, None] - points[None])
    match = (np.minimum(gap, 1 - gap).max(axis=2) < 1e-6).sum(axis=0)
    assert len(points) == n**3 // 2 and (match == 2).all()
    with pytest.raises(ValueError, match="even"):
        folded(3)


def test_saved_cells_are_rebuilt_exactly():
    p = Larger(("Pd", "Y"), 0.35, 40.0, 1.4, ((0.9, 0.2, 0.3), (0.1, 0.4, 0.75)), (0.4, 0.5, 0.1))
    for q in (p, Larger((), 0.35, 8.0, 2.0, ((0, 0, 0), (0.5, 0.4, 0.3)))):
        a, b = q.atoms(), rebuilt(cells._plain(q.atoms())).atoms()
        assert a.get_chemical_symbols() == b.get_chemical_symbols()
        assert np.abs(a.positions - b.positions).max() < 1e-4
        assert np.abs(a.cell.array - b.cell.array).max() < 1e-4


@pytest.mark.parametrize("pressure", [0.0, 200.0])
def test_relaxation_slope_matches_finite_differences(pressure):
    rods, rng = Rods(sample().atoms(), 2), np.random.default_rng(1)
    v = rods.start + rng.normal(0, 0.03, rods.start.size)

    def enthalpy(v):
        a = rods.atoms(v)
        return emt(a)[0] + pressure * EV_A3_GPA * a.get_volume()

    slope = rods.gradient(v, *emt(rods.atoms(v))[1:], pressure)
    for _ in range(6):
        way = rng.normal(size=v.size)
        measured = (enthalpy(v + 1e-5 * way) - enthalpy(v - 1e-5 * way)) / 2e-5
        assert slope @ way == pytest.approx(measured, rel=1e-4, abs=1e-5)


def test_relaxation_goes_downhill_and_keeps_every_spacing():
    start = sample().atoms()
    best, h, path = relax(emt, start, 2, 50.0, steps=40)
    assert h == min(path) < path[0] - 0.1 and len(path) <= 40
    for pair in ((2, 3), (4, 5)):
        assert best.get_distance(*pair) == pytest.approx(0.9, abs=1e-9)


class FakeEngine:
    """A smooth energy with a known best cell, in place of pw.x."""

    def __init__(self):
        self.solved, self.asked = 0, []

    def energy(self, atoms, settings=None, *, label=""):
        self.asked.append(label)
        volume, edges = atoms.get_volume(), np.diag(atoms.cell.array)
        return -2000 + 4000 / volume**2 + (edges[2] / edges[0] - 1.4) ** 2


@pytest.mark.parametrize("pressure", larger_run.PRESSURES)
def test_both_methods_get_equal_calls_and_a_stopped_run_resumes(tmp_path, monkeypatch, pressure):
    monkeypatch.setattr(
        larger_run.learn, "minimize", lambda exe, *a: larger_run.guess(*a, seed=len(a[0]))
    )
    (tmp_path / "searches").mkdir()
    records = []
    for method in larger_run.METHODS:
        engine = FakeEngine()
        job = (engine, None, ("Pd", "Y"), 1, pressure, method, 40, 25, tmp_path)
        r = larger_run.search(*job)
        assert [len(s["best_after"]) for s in r["stages"]] == [40, 25]
        assert r["calculated"] == engine.asked.count(r["case"])
        assert r["calculated"] + sum(s["rejected"] for s in r["stages"]) == 65
        p = Larger(**{k: v for k, v in r["point"].items()})
        energy = engine.energy(p.atoms()) + pressure * EV_A3_GPA * p.volume
        assert r["enthalpy_ev"] == pytest.approx(energy, abs=2e-3)
        assert r["stages"][1]["best_after"][-1] < larger_run.CAP - larger_run.SHIFT
        before = len(engine.asked)
        again = larger_run.search(*job)  # finished searches are read back
        assert again["enthalpy_ev"] == r["enthalpy_ev"] and len(engine.asked) == before
        records.append(r)
    assert records[0]["stages"][0]["box"] == records[1]["stages"][0]["box"]


def test_every_pair_of_metals_is_searched_in_a_box_that_holds_the_known_cells():
    listed = list(larger_run.cases())
    assert len(listed) == len(set(listed)) == 21
    for hosts, pairs in listed:
        for pressure in larger_run.PRESSURES:
            box = larger_run.axes(hosts, pairs, pressure)
            p = larger_run.point(hosts, pairs, box, [n // 2 for *_, n in box])
            assert (p.hosts, len(p.centres)) == (hosts, pairs)
            low, step, n = box[0]
            known = sum(larger_run.VOLUMES[pressure][h] for h in hosts or ("", ""))
            assert low < known < low + step * n
            near = larger_run.around(p)
            middle = larger_run.point(hosts, pairs, near, [n // 2 for *_, n in near])
            assert np.abs(middle.atoms().positions - p.atoms().positions).max() < 0.02


def test_savings_leave_out_the_energy_of_alloying():
    metals = {
        m: [(v, e + (v - 10) ** 2) for v in (8.0, 9.0, 10.0, 11.0, 12.0)]
        for m, e in {"Pd": -5.0, "Y": -7.0}.items()
    }
    parts = Balance({0.35: -20.0, 0.75: -30.0}, metals, {0.0: -30.0}, {("PdY", 0.0): -14.0})
    # Two pairs at -20 and metals at -12 make -52. The alloy itself already gives 2 eV.
    assert parts.saved(-54.0, ("Pd", "Y"), 2, 0.0) == pytest.approx(1.0, abs=1e-3)
    assert parts.saved(-54.0, ("Pd", "Y"), 2, 0.0, alloy=True) == pytest.approx(0.0, abs=1e-3)
    assert parts.saved(-40.0, (), 2, 0.0, alloy=True) == pytest.approx(0.0, abs=1e-9)
