"""Harder tests of the best cells: known starting points, full relaxation and finer settings.

same     doubled one-metal cells must reproduce their one-metal energies
alloys   two-metal cells without deuterium, as a second starting point for the energy balance
seeds    the best one-metal cells rebuilt as two-metal cells
relax    slide the best cells downhill with forces and stress, every pair kept rigid
strict   finer electronic settings for everything that enters the final comparison
"""

from __future__ import annotations

import argparse
import csv
import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.neighborlist import neighbor_list

from .cells import EV_A3_GPA, Engine, Point, Settings, best_known, read_energies
from .check import spaced
from .larger import Larger, allowed, doubled, folded, mesh, rebuilt
from .larger_run import PRESSURES, SPACING, cases, enthalpy, label
from .reference import METAL_A3, metal, molecule
from .relax import relax
from .run import HOSTS
from .runners import refined

ONE = Path("results/structure_search")
FINE = Settings(cutoff_ry=56, density_ry=580)
# Distance between momentum points in 1/Å. The searches and the relaxation use 0.6, which
# leaves errors of up to 0.14 eV per pair, so the choice between cells rests on a finer mesh.
RELAX_STEP, FINE_STEP = 0.6, 0.4
SHAPES = (0.8, 1.0, 1.2, 1.42, 1.7)  # c/a of cells without deuterium; 1 is CsCl and √2 is CuAu
SQUEEZE = {0.0: (0.85, 0.95, 1.05), 200.0: (0.45, 0.52, 0.60)}


@cache
def one_metal(host, pressure, spacing=SPACING) -> Point:
    """Best known one-metal cell. Read once, so finish those searches first.

    At 200 GPa the fine settings choose it, because the search mesh is too coarse there.
    """
    if pressure:
        return refined(ONE)[host, spacing][1]
    rows = read_energies(ONE / "energies.csv", ONE / "checks" / "random_energies.csv")
    return best_known(rows, host, spacing, pressure)[1]


def bare(hosts, volume, ratio) -> Atoms:
    return Larger(hosts, SPACING, volume, ratio, ()).atoms()


def same(engine, jobs):
    """Energy per pair of each best one-metal cell and of its double, on matching points."""

    def job(task):
        host, pressure = task
        p = one_metal(host, pressure)
        big, small = doubled(p), p.atoms()
        fine = engine.energy(small, Settings(mesh=6), label="same fine")
        return {
            "host": host,
            "pressure_gpa": pressure,
            "one_metal_ev": engine.energy(small, Settings(mesh=4), label="same one"),
            "doubled_ev": engine.energy(big.atoms(), label="same two", kpoints=folded(4)) / 2,
            "search_mesh_error_ev": engine.energy(big.atoms(), Settings(mesh=mesh(big))) / 2 - fine,
            "one_metal_mesh_error_ev": engine.energy(small, label="same three") - fine,
        }

    return list(jobs(job, [(h, g) for h in ("", *HOSTS) for g in PRESSURES]))


def alloys(engine, jobs):
    def job(task):
        hosts, pressure, k, ratio = task
        volume = k * sum(METAL_A3[h] for h in hosts)
        atoms = bare(hosts, volume, ratio)
        try:
            energy = engine.energy(atoms, Settings(mesh=spaced(atoms, 0.8)), label="alloy")
        except RuntimeError as error:
            print("alloy", *task, error, flush=True)
            return None
        return {
            "hosts": hosts,
            "pressure_gpa": pressure,
            "volume": volume,
            "ratio": ratio,
            "enthalpy_ev": energy + pressure * EV_A3_GPA * volume,
        }

    tasks = [
        (hosts, pressure, k, ratio)
        for hosts in combinations_with_replacement(HOSTS, 2)
        for pressure in PRESSURES
        for k in SQUEEZE[pressure]
        for ratio in SHAPES
    ]
    return [r for r in jobs(job, tasks) if r]


def seeds(engine, jobs):
    """Each parent's best one-metal cell, doubled, with the second metal swapped in."""

    def job(task):
        hosts, pairs, pressure, parent, scale = task
        p = one_metal(parent, pressure)
        others = [one_metal(h, pressure).volume for h in hosts] if hosts else [p.volume] * 2
        order = hosts if not hosts or hosts[0] == parent else hosts[::-1]
        q = replace(doubled(p, order), volume=scale * sum(others))
        if pairs == 1:
            q = replace(q, centres=q.centres[:1])
        if not allowed(q):
            return None
        try:
            h = enthalpy(engine, q, pressure, label(hosts, pairs, pressure))
        except RuntimeError as error:
            print("seed", *task, error, flush=True)
            return None
        return {"case": label(hosts, pairs, pressure), "enthalpy_ev": h, "point": q.__dict__}

    tasks = [
        (hosts, pairs, pressure, parent, scale)
        for pressure in PRESSURES
        for hosts, pairs in cases()
        for parent in dict.fromkeys(hosts or ("",))
        for scale in ((1.0,) if pairs == 2 else (0.8, 0.9))
    ]
    return [r for r in jobs(job, tasks) if r]


def rows_by_case(out, pressure):
    """Every calculated cell, as {(sorted metals, pairs): [(enthalpy, structure)]}."""
    found = {}
    with (Path(out) / "energies.csv").open(newline="") as stream:
        for r in csv.DictReader(stream):
            if r["label"] == "zero" or r["label"].split()[0] in ("same", "alloy", "strict", "rank"):
                continue
            s = json.loads(r["structure"])
            hosts = tuple(sorted((x for x in s["symbols"] if x != "H"), key=HOSTS.index))
            pairs = (len(s["symbols"]) - len(hosts)) // 2
            h = float(r["energy_ev"]) + pressure * EV_A3_GPA * float(r["volume_a3"])
            found.setdefault((hosts, pairs), []).append((h, s))
    return {k: sorted(v, key=lambda t: t[0]) for k, v in found.items()}


def clear(atoms):
    """The same limits as in the searches, for a cell of any shape."""
    n = len([s for s in atoms.get_chemical_symbols() if s != "H"])
    i, j, d = neighbor_list("ijd", atoms, 2.0)
    metals = (i < n).astype(int) + (j < n)
    near = [d[metals == k].min(initial=9.0) for k in range(3)]
    return near[0] > SPACING - 1e-6 and near[1] > 0.9 and near[2] > 1.9


def rank(engine, jobs, out, count=8):
    """Recalculate the lowest cells of each case, whichever method found them."""

    def job(task):
        name, pressure, coarse, p = task
        atoms = p.atoms()
        settings = Settings(mesh=spaced(atoms, FINE_STEP))
        try:
            energy = engine.energy(atoms, settings, label=f"rank {name}")
        except RuntimeError as error:
            print("rank", name, error, flush=True)
            return None
        h = energy + pressure * EV_A3_GPA * p.volume
        return {"case": name, "coarse_ev": coarse, "enthalpy_ev": h, "point": p.__dict__}

    tasks = []
    for pressure in PRESSURES:
        found = rows_by_case(out, pressure)
        for hosts, pairs in cases():
            chosen = []
            for h, s in found.get((hosts, pairs), []):
                if all(abs(h - g) > 0.02 for g, _ in chosen):  # skip copies of a chosen cell
                    chosen.append((h, rebuilt(s)))
                if len(chosen) == count:
                    break
            tasks += [(label(hosts, pairs, pressure), pressure, *c) for c in chosen]
    return [r for r in jobs(job, tasks) if r]


def relaxed(engine, jobs, out, steps, starts):
    """Relax the best distinct cells of each case, and the best one-metal cells beside them."""

    def job(task):
        name, atoms, pairs, pressure = task
        settings = Settings(mesh=spaced(atoms, RELAX_STEP))

        def solve(a):
            return engine.slopes(a, settings, label=name)

        try:
            best, h, path = relax(solve, atoms, pairs, pressure, steps=steps, valid=clear)
        except RuntimeError as error:
            print("relax", name, error, flush=True)
            return None
        print(f"relax {name} {path[0]:.3f} -> {h:.3f} eV in {len(path)} steps", flush=True)
        return {
            "case": name,
            "pairs": pairs,
            "pressure_gpa": pressure,
            "from_ev": path[0],
            "enthalpy_ev": h,
            "steps": len(path),
            "structure": {
                "symbols": best.get_chemical_symbols(),
                "cell": np.round(best.cell.array, 6).tolist(),
                "positions": np.round(best.positions, 6).tolist(),
            },
        }

    ranked = json.loads((Path(out) / "checks" / "rank.json").read_text())
    tasks = [
        (
            f"alloy_{''.join(hosts)}_{pressure:.0f}GPa",
            bare(hosts, r["volume"], r["ratio"]),
            0,
            pressure,
        )
        for (hosts, pressure), r in lowest_alloys(out).items()
    ]
    for pressure in PRESSURES:
        for host in ("", *HOSTS):
            name = f"{host or 'D'}_one_{pressure:.0f}GPa"
            tasks.append((name, one_metal(host, pressure).atoms(), 1, pressure))
        for hosts, pairs in cases():
            name = label(hosts, pairs, pressure)
            chosen = sorted(
                (r["enthalpy_ev"], n) for n, r in enumerate(ranked) if r["case"] == name
            )
            for _, n in chosen[:starts]:
                tasks.append((name, Larger(**ranked[n]["point"]).atoms(), pairs, pressure))
    tasks.append(("D_rest_200GPa", one_metal("", 200.0, 0.75).atoms(), 1, 200.0))
    unique = {json.dumps([t[0], np.round(t[1].positions, 5).tolist()]): t for t in tasks}
    return [r for r in jobs(job, unique.values()) if r]


def lowest_alloys(out):
    """Best cell without deuterium for each pair of metals and pressure."""
    lowest = {}
    for r in json.loads((Path(out) / "checks" / "alloys.json").read_text()):
        key = tuple(r["hosts"]), r["pressure_gpa"]
        if key not in lowest or r["enthalpy_ev"] < lowest[key]["enthalpy_ev"]:
            lowest[key] = r
    return lowest


def strict(engine, jobs, out):
    """Finer energies of the relaxed cells and of the free pair, metals and alloys."""
    relaxed_rows = json.loads((Path(out) / "checks" / "relax.json").read_text())
    tasks = [("gas", s, molecule(s), None, 0.0) for s in (SPACING, 0.75)]
    best = {}
    for r in relaxed_rows:
        if r["case"] not in best or r["enthalpy_ev"] < best[r["case"]]["enthalpy_ev"]:
            best[r["case"]] = r
    for name, r in best.items():
        s = r["structure"]
        atoms = Atoms(s["symbols"], positions=s["positions"], cell=s["cell"], pbc=True)
        tasks.append(("cell", name, atoms, FINE_STEP, r["pressure_gpa"]))
    for host, volume in METAL_A3.items():
        for k in (0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.94, 1.0, 1.06, 1.12):
            tasks.append(("metal", host, metal(host, k * volume), FINE_STEP, None))

    def job(task):
        kind, name, atoms, step, pressure = task
        settings = replace(FINE, mesh=1 if step is None else spaced(atoms, step))
        try:
            energy = engine.energy(atoms, settings, label="strict", isolated=step is None)
        except RuntimeError as error:
            print("strict", kind, name, error, flush=True)
            return None
        volume = atoms.get_volume()
        return {
            "kind": kind,
            "name": name,
            "pressure_gpa": pressure,
            "volume": volume,
            "energy_ev": energy,
        }

    return [r for r in jobs(job, tasks) if r]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("kind", choices=("same", "alloys", "seeds", "rank", "relax", "strict"))
    p.add_argument("--pw", required=True)
    p.add_argument("--pseudo", required=True)
    p.add_argument("--out", default="results/larger_cells")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--steps", type=int, default=25, help="most electronic calculations per cell")
    p.add_argument("--starts", type=int, default=2, help="cells relaxed for each case")
    args = p.parse_args(argv)
    out = Path(args.out)
    (out / "checks").mkdir(parents=True, exist_ok=True)
    engine = Engine(args.pw, args.pseudo, out / "energies.csv")
    with ThreadPoolExecutor(args.jobs) as pool:

        def jobs(work, tasks):
            return pool.map(work, tasks)

        if args.kind == "relax":
            rows = relaxed(engine, jobs, out, args.steps, args.starts)
        elif args.kind in ("rank", "strict"):
            rows = {"rank": rank, "strict": strict}[args.kind](engine, jobs, out)
        else:
            rows = {"same": same, "alloys": alloys, "seeds": seeds}[args.kind](engine, jobs)
    (out / "checks" / f"{args.kind}.json").write_text(json.dumps(rows, indent=1) + "\n")
    print(engine.solved, "new calculations", flush=True)


if __name__ == "__main__":
    main()
