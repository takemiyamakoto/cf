import csv
import json
import math
import shutil
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from ase.neighborlist import neighbor_list

from cf import molecule
from cf.search import closeness, learn, run
from cf.search.cells import (
    EV_A3_GPA,
    METAL_D,
    METAL_METAL,
    Engine,
    Point,
    _plain,
    allowed,
    best_known,
    read_energies,
    read_log,
)
from cf.search.check import turned
from cf.search.report import checks, enthalpy, summary
from cf.search.run import HOSTS, axes, point

LOG = """!    total energy              =     -10.00000000 Ry
     convergence has been achieved in   6 iterations
CF FP invalid={} divide_by_zero=0 overflow=0 underflow=1
"""


def distances(p):
    atoms = p.atoms()
    i, j, d = neighbor_list("ijd", atoms, 3.5)
    metals = (atoms.numbers[i] != 1).astype(int) + (atoms.numbers[j] != 1)
    return [d[metals == n] for n in range(3)]


def test_cell_has_requested_volume_and_spacing():
    p = Point("Ti", 0.75, 24.0, math.sqrt(2), 0.5, 0.0, 0.25)
    atoms = p.atoms()
    assert atoms.get_volume() == pytest.approx(24.0)
    assert np.linalg.norm(np.diff(atoms.positions[-2:], axis=0)) == pytest.approx(0.75)
    # c/a = √2 is the fcc lattice: twelve equal metal neighbours at a_fcc/√2
    near = distances(p)[2]
    assert (np.abs(near - (4 * 24.0) ** (1 / 3) / math.sqrt(2)) < 1e-6).sum() == 12


def test_overlap_filter_matches_an_independent_neighbour_list():
    rng = np.random.default_rng(3)
    seen = set()
    for host in ("", *HOSTS):
        for spacing in (0.35, 0.75):
            for _ in range(12):
                p = point(host, spacing, [int(rng.integers(0, n + 1)) for *_, n in axes(host)])
                dd, md, mm = distances(p)
                clear = (
                    (dd > spacing - 1e-6).all()
                    and (md >= METAL_D).all()
                    and (mm >= METAL_METAL).all()
                )
                assert allowed(p) == clear
                seen.add(clear)
    assert seen == {True, False}


def test_turning_the_pair_keeps_its_spacing_and_centre():
    p = Point("Pd", 0.35, 20.0, 1.3, 0.3, 0.2, 0.4)
    a, b = p.atoms(), turned(p)
    assert b.get_distance(1, 2) == pytest.approx(0.35)
    assert b.positions[1:].mean(axis=0) == pytest.approx(a.positions[1:].mean(axis=0))


def test_log_reader_accepts_underflow_and_rejects_real_faults():
    assert read_log(LOG.format(0)) == pytest.approx(-136.05693, abs=1e-4)
    with pytest.raises(RuntimeError, match="fault"):
        read_log(LOG.format(1))
    with pytest.raises(RuntimeError, match="converge"):
        read_log(LOG.format(0).replace("achieved", "not"))


def test_finished_energies_are_not_calculated_again(tmp_path):
    engine = Engine("missing", tmp_path, tmp_path / "e.csv")
    atoms = Point("", 0.75, 8.0, 1.0).atoms()
    with pytest.raises(FileNotFoundError):
        engine.energy(atoms)
    import hashlib

    from cf import qe

    text = qe.input_text(atoms, 3, 0.2, 32, 260, offset=1)
    text = text.replace("1.d-7", "1.d-5").replace("disk_io='low'", "disk_io='none'")
    key = hashlib.sha256(text.encode()).hexdigest()[:20]
    with (tmp_path / "e.csv").open("a") as stream:
        stream.write(f"{key},x,-31.5,8.0,{{}},{{}}\n")
    assert Engine("missing", tmp_path, tmp_path / "e.csv").energy(atoms) == -31.5


def test_rate_estimate_matches_the_exact_free_molecule():
    exact = molecule.benchmark()
    energy = exact["ground_energy_ev"] - closeness.WELL_EV
    assert closeness.log10_rate(energy) == pytest.approx(exact["log10_point_rate_s"], abs=0.3)


def test_required_energy_falls_by_what_the_structure_saves():
    free = closeness.energy_for_rate(5.8e-11)
    assert closeness.log10_rate(free) == pytest.approx(math.log10(5.8e-11), abs=0.01)
    assert free - closeness.energy_for_rate(5.8e-11, -10.0) == pytest.approx(10.0, abs=0.01)


@pytest.mark.skipif(
    not shutil.which("rustc") or not (learn.checkout() / learn.SOURCE).is_dir(),
    reason="needs rustc and a Makoto checkout",
)
def test_makoto_finds_a_coupled_minimum_through_the_bridge(tmp_path):
    goal, calls = (137, 802, 455, 610, 71), []

    def cost(x):
        d = [a - b for a, b in zip(x, goal)]
        calls.append(x)
        return 1000 + sum(v * v for v in d) + abs(d[0] * d[1]) // 2

    exe = learn.build(tmp_path)
    best, where = learn.minimize(exe, [1000] * 5, 250, cost)
    assert best == min(map(cost, calls[:250])) and len(set(calls)) == 250
    assert max(abs(a - b) for a, b in zip(where, goal)) <= 5
    with pytest.raises(ValueError, match="nonnegative integer"):
        learn.minimize(exe, [10], 3, lambda x: -1)


@pytest.mark.parametrize("pressure", [0.0, 200.0])
def test_run_ranks_cells_at_any_pressure(tmp_path, monkeypatch, pressure):
    """At 200 GPa the pressure term once pushed every cell over the cost cap."""

    class FakeEngine:
        solved = 0

        def __init__(self, *_):
            pass

        def energy(self, atoms, **_):
            v = atoms.get_volume()
            return -1650.0 + 4000 / v**2  # stiff enough to resist 200 GPa

    def sample(exe, maxes, budget, cost):
        rng = np.random.default_rng(0)
        points = [tuple(int(rng.integers(0, n + 1)) for n in maxes) for _ in range(budget)]
        costs = [cost(x) for x in points]
        assert len(set(costs)) > budget // 2
        return min(zip(costs, points))

    monkeypatch.setattr(run, "Engine", FakeEngine)
    monkeypatch.setattr(run.learn, "build", lambda folder: None)
    monkeypatch.setattr(run.learn, "digests", dict)
    monkeypatch.setattr(run.learn, "minimize", sample)
    options = f"--pw x --pseudo x --out {tmp_path} --hosts Ti --spacings 0.35 --budget 60"
    assert run.main([*options.split(), "--pressures", str(pressure)]) == 0
    r = json.loads(
        (tmp_path / "searches" / f"Ti_0.35A_{pressure:.0f}GPa_standard.json").read_text()
    )
    v = r["point"]["volume"]
    assert r["enthalpy_ev"] == pytest.approx(
        -1650 + 4000 / v**2 + pressure * EV_A3_GPA * v, abs=1e-3
    )
    assert v < 24 if pressure else v > 34


def test_limits_are_reported_for_volume_and_shape_only():
    box = axes("Ti", True)
    n = [m for *_, m in box]
    assert run.at_limit(box, [0, n[1], 0, 0, 0]) == ["volume", "ratio"]
    assert run.at_limit(box, [5, 5, 0, n[3], 0]) == []


def test_best_known_cell_is_rebuilt_exactly_and_respects_pressure(tmp_path):
    engine = Engine("missing", tmp_path, tmp_path / "e.csv")
    small = Point("Ti", 0.35, 12.0, 2.66, 0.06, 0.26, 0.3)
    large = Point("Ti", 0.35, 30.0, 1.5, 0.5, 0.0, 0.24)
    with engine.cache.open("a", newline="") as stream:
        for p, e in ((small, -10.0), (large, -12.0)):
            row = (f"k{e}", "TiD2 s=0.35", e, p.volume, "{}", json.dumps(_plain(p.atoms())))
            csv.writer(stream, lineterminator="\n").writerows([row, row])  # a repeat counts once
    rows = read_energies(engine.cache, tmp_path / "absent.csv")
    for pressure, p in ((0.0, large), (200.0, small)):
        h, q, count = best_known(rows, "Ti", 0.35, pressure)
        assert count == 2 and h == pytest.approx(
            rows[p is large]["energy"] + pressure * EV_A3_GPA * p.volume
        )
        assert np.abs(q.atoms().positions - p.atoms().positions).max() < 1e-4
        assert np.abs(q.atoms().cell.array - p.atoms().cell.array).max() < 1e-4
        box = run.around(q)
        middle = run.point("Ti", 0.35, [n // 2 for *_, n in box], box)
        assert middle.volume == pytest.approx(p.volume) and middle.z == pytest.approx(p.z, abs=1e-5)


def test_metal_enthalpy_finds_an_enclosed_minimum():
    k, v0 = 1.2, 17.0  # E = k (V - V0)²/(2 V0), so P = -k (V - V0)/V0
    scan = [(v, k * (v - v0) ** 2 / (2 * v0)) for v in np.linspace(7, 20, 9)]
    pressure = 0.4 / EV_A3_GPA
    h, v = enthalpy(scan, pressure)
    assert v == pytest.approx(v0 * (1 - 0.4 / k), abs=0.02)
    assert h == pytest.approx(k * (v - v0) ** 2 / (2 * v0) + 0.4 * v, abs=1e-3)
    with pytest.raises(ValueError, match="enclose"):
        enthalpy(scan, 20 * pressure)


def test_archived_results_follow_from_the_saved_energies():
    folder = Path(__file__).parents[1] / "results" / "structure_search"
    rows, facts = summary(folder)
    assert facts == json.loads((folder / "summary.json").read_text())
    with (folder / "structures.csv").open(newline="") as stream:
        saved = [float(r["saved_ev"]) for r in csv.DictReader(stream)]
    assert saved == [r["saved_ev"] for r in rows]
    close = {
        (r["structure"], r["pressure_gpa"]): r["saved_ev"] for r in rows if r["spacing_a"] == 0.35
    }
    for pressure in (0.0, 200.0):
        alone = close.pop(("deuterium alone", pressure))
        assert alone < 1 and max(v for (_, p), v in close.items() if p == pressure) < alone
    text = (folder / "README.md").read_text()
    assert f"{facts['structures_calculated']:,} small cells" in text
    assert facts["energy_needed_free_ev"] > 200


def test_every_metal_settled_at_200_gpa_and_fine_settings_keep_deuterium_ahead():
    folder = Path(__file__).parents[1] / "results" / "structure_search"
    for host in HOSTS:
        last = json.loads((folder / "searches" / f"{host}_0.35A_200GPa_zoom3.json").read_text())
        assert last["gain_ev"] < 0.05 and not last["at_limit"]
        assert last["enthalpy_ev"] == pytest.approx(
            last["started_from_ev"] - last["gain_ev"], abs=2e-3
        )
    with (folder / "checks.csv").open(newline="") as stream:
        saved = [tuple(r.values()) for r in csv.DictReader(stream)]
    assert saved == [tuple(map(str, r)) for r in checks(folder)]
    fine = {name: float(ev) for kind, name, s, ev in saved if "finer" in kind and s == "0.35"}
    assert len(fine) == 5 and max(fine, key=fine.get) == "deuterium alone"
    text = (folder / "README.md").read_text("utf-8")
    for name, ev in fine.items():
        first = f"{name.removesuffix('D2')} + D₂" if name.endswith("D2") else "Deuterium alone"
        row = next(line for line in text.splitlines() if line.startswith(f"| {first} |"))
        shown = float(row.split("|")[4].strip(" *").replace("−", "-"))
        assert shown == pytest.approx(ev, abs=0.006)


def test_web_page_quotes_the_saved_search():
    root = Path(__file__).parents[1]
    folder = root / "results" / "structure_search"
    facts = json.loads((folder / "summary.json").read_text())
    with (folder / "checks.csv").open(newline="") as stream:
        fine = [
            float(r["saved_ev"])
            for r in csv.DictReader(stream)
            if "finer" in r["check"] and r["spacing_a"] == "0.35"
        ]
    text = (root / "src/cf/viewer/page.html").read_text("utf-8")
    assert f"{facts['structures_calculated']:,} small crystal cells" in text
    assert "less than 1 electronvolt" in text
    assert fine and max(*fine, facts["best_200gpa"]["saved_ev"]) < 1
    assert f"about {int(facts['energy_needed_free_ev'])} to fuse" in text
    readme = (root / "README.md").read_text("utf-8")
    assert f"[A search of {facts['structures_calculated']:,} small cells]" in readme
    assert f"less than 1 eV of the {int(facts['energy_needed_free_ev'])} eV a pair needs" in readme


def test_runners_up_are_different_cells_and_start_with_the_best():
    from cf.search.runners import APART, different, distance

    p = Point("Ti", 0.35, 12.0, 2.0, 0.5, 0.0, 0.25)
    # The same place seen from another atom, mirrored, or with a and b swapped.
    for q in ((0.0, 0.5, 0.75), (0.5, 0.0, -0.25), (0.0, 0.5, 0.25)):
        assert distance(p, replace(p, x=q[0], y=q[1], z=q[2])) < 1e-9
    assert distance(p, replace(p, x=0.3)) > APART and distance(p, replace(p, volume=13.5)) > APART
    folder = Path(__file__).parents[1] / "results" / "structure_search"
    rows = read_energies(folder / "energies.csv", folder / "checks" / "random_energies.csv")
    cells = different(rows, "Ti", 8)
    assert cells[0][0] == pytest.approx(best_known(rows, "Ti", 0.35, 200.0)[0])
    assert [h for h, _ in cells] == sorted(h for h, _ in cells)
    assert all(distance(a[1], b[1]) > APART for n, a in enumerate(cells) for b in cells[:n])


def test_a_recheck_replaces_the_best_cell_only_when_its_fine_energy_is_lower(tmp_path):
    from cf.search.runners import refined

    (tmp_path / "checks").mkdir()
    engine = Engine("missing", tmp_path, tmp_path / "energies.csv")
    first, rest = Point("", 0.35, 3.2, 1.86), Point("", 0.75, 3.2, 2.1)
    with engine.cache.open("a", newline="") as stream:
        for n, q in enumerate((first, rest)):
            row = (f"k{n}", "D2", -20.0, q.volume, "{}", json.dumps(_plain(q.atoms())))
            csv.writer(stream, lineterminator="\n").writerow(row)

    def save(name, rows):
        (tmp_path / "checks" / f"{name}.json").write_text(json.dumps(rows))

    fine = {"label": "pressed", "host": "", "energy_ev": -1.0}
    save(
        "pressed",
        [
            {**fine, "spacing_a": 0.35, "enthalpy_ev": -17.0},
            {**fine, "spacing_a": 0.75, "enthalpy_ev": -24.0},
        ],
    )
    assert refined(tmp_path)["", 0.35] == (
        -17.0,
        best_known(read_energies(engine.cache), "", 0.35, 200.0)[1],
    )
    cell = {"host": "", "volume": 3.6, "ratio": 1.5, "x": 0.0, "y": 0.0, "z": 0.0}
    save("runners", [{**cell, "fine_ev": None}, {**cell, "fine_ev": -17.2}])
    save("runners_rest", [{**cell, "fine_ev": -23.9}])
    best = refined(tmp_path)
    assert best["", 0.35] == (-17.2, Point("", 0.35, 3.6, 1.5))
    assert best["", 0.75][0] == -24.0 and best["", 0.75][1].volume == pytest.approx(3.2)


def test_the_page_reports_every_rechecked_cell_and_what_it_changed():
    folder = Path(__file__).parents[1] / "results" / "structure_search"
    text = (folder / "README.md").read_text("utf-8")
    section = text.split("## Did the coarse mesh hide a better cell?")[1].split("\n## ")[0]
    table = [
        [cell.strip() for cell in line.split("|")[1:4]]
        for line in section.splitlines()
        if "0.35 Å |" in line or "0.75 Å |" in line
    ]
    first = {
        (r["host"], r["spacing_a"]): r["enthalpy_ev"]
        for r in json.loads((folder / "checks" / "pressed.json").read_text())
        if r["label"] == "pressed"
    }
    found = []
    for name, spacing in (("runners", 0.35), ("runners_rest", 0.75)):
        rows = json.loads((folder / "checks" / f"{name}.json").read_text())
        for host in dict.fromkeys(r["host"] for r in rows):
            here = [r for r in rows if r["host"] == host]
            assert all(r["middle_ev"] is not None for r in here)  # the page says none failed
            ranked = sorted(here, key=lambda r: r["middle_ev"])
            assert all(r["fine_ev"] is not None for r in ranked[:3])
            # The shift to fine settings varies less than the lead over the first cell left out.
            shifts = [r["fine_ev"] - r["middle_ev"] for r in ranked[:3]]
            assert max(shifts) - min(shifts) < ranked[3]["middle_ev"] - ranked[0]["middle_ev"]
            lower = min(r["fine_ev"] for r in here if r["fine_ev"] is not None)
            found.append((host, spacing, len(here), min(0.0, lower - first[host, spacing])))
    assert len(table) == len(found) == 6
    for (label, count, gain), (host, spacing, cells, change) in zip(table, found, strict=True):
        assert label.startswith(f"{host} + D₂" if host else "Deuterium")
        assert f"{spacing:.2f} Å" in label and int(count) == cells
        assert float(gain.replace("−", "-")) == pytest.approx(change, abs=0.0051)
