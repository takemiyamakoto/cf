"""Tables of required distances, their numerical checks and known materials.

Each finished row is appended to a cache under run/required, so an interrupted
command continues where it stopped. The cache name contains a digest of the
code that produces its rows.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import inspect
import json
import math
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from functools import cache
from pathlib import Path

from .. import approach, crystals, dynamics, pair, study
from ..refined_replay import LARGEST
from ..screening import highest_resolution
from . import checks, model
from .model import STANDARD, Family, Well

BARE, NONE = math.inf, 0.0  # full repulsion, no repulsion
QUANTA_MEV = (25.0, 37.0, 100.0, 250.0, 500.0, 1000.0, 3000.0, 10000.0, None)
SCREENING_A = (NONE, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4, BARE)
SOLVER_LIMIT_A = 0.3  # shortest distance pair.solve accepts

# Shortest deuteron pair found in a crystal structure refined from neutron
# diffraction: NdNiInD1.19, c (2z - 1) with c = 4.5752 Å and z = 0.6707.
# Yartys et al. (2002), Crystallography Open Database entry 1532410.
SHORTEST_HYDRIDE_A = 4.5752 * (2 * 0.6707 - 1)
# Beam experiments fit energies up to 1000 ± 250 eV for D-D in palladium,
# Schenkel et al. (2019). A static Yukawa cloud shifts a pair at contact by
# e²/length. Reading the fit that way is a what-if and has no derivation.
BEAM_FIT_EV = 1000.0


def _number(x):
    if isinstance(x, float) and math.isfinite(x):
        return float(f"{x:.10g}")
    return x


def describe(well: Well, s: pair.Spectrum, pairs_cm3: float) -> dict:
    """Both tests and the state of the pair at one distance."""
    form, b = model.shape(s), model.balance(s)
    ratio = form.gap_mev / well.quantum_mev
    return {
        "distance_a": well.distance_a,
        "power_margin": model.power_margin(s, pairs_cm3),
        "drive_margin": b.drive_gain,
        "log10_rate_s": b.passive_rate,
        "log10_power_w_cm3": model.log10_power(b.passive_rate, pairs_cm3),
        "mean_separation_a": form.mean_a,
        "spread_a": form.spread_a,
        "pair_quantum_mev": well.quantum_mev,
        "solved_gap_mev": form.gap_mev,
        "gap_ratio": ratio,
        "scope": "inside" if round(ratio, 6) <= model.SCOPE_RATIO else "outside",
        "solver": "public" if well.public else "extended",
        "levels": len(s.psi),
        "work_ev": b.work_ev,
        "extra_ratio": b.extra_ratio,
        **b.diagnostics,
    }


def crossings(key: tuple[float | None, float]) -> list[dict]:
    """The distances where one family of wells passes each test, and two limits."""
    family = Family(*key)
    density = model.pair_density_cm3()
    solve = cache(lambda d: model.settled(family.well(d)))
    grid = family.distances()

    def drive(d):
        return model.drive_margin(solve(d))

    power = model.outermost(lambda d: model.power_margin(solve(d), density), grid)
    # The drive test is far stricter, so continue from there when that holds.
    below = grid
    if power and drive(power) < 0:
        below = [power, *grid[grid < 0.999 * power]]
    found = {
        "power": power,
        "drive": model.outermost(drive, below) if len(below) > 1 else None,
        "scope_limit": model.outermost(
            lambda d: model.scope_margin(solve(d), family.well(d).quantum_mev), grid
        ),
    }
    if not found["drive"]:
        found["search_limit"] = model.SHORTEST_A
    if family.well(SOLVER_LIMIT_A).public:
        found["solver_limit"] = SOLVER_LIMIT_A
    label = {
        "quantum_mev": "bond" if family.quantum_mev is None else family.quantum_mev,
        "screening_a": family.screening_a,
    }
    return [
        {**label, "criterion": name, **describe(family.well(d), solve(d), density)}
        if d
        else {**label, "criterion": name, "distance_a": None}
        for name, d in found.items()
    ]


# Known distances


def references() -> list[dict]:
    """Distances and quanta to compare with. quantum_basis says how each quantum is known."""
    rows = [
        {
            "name": c.name,
            "kind": "crystal in this project",
            "distance_a": crystals.shells(c)[0].distance_a,
            "quantum_mev": c.quantum_mev,
            "quantum_basis": "catalog input",
        }
        for c in study.structure_set(study.Plan())
    ]
    rows += [
        {
            "name": "NdNiInD1.19",
            "kind": "shortest pair refined from neutron diffraction",
            "distance_a": SHORTEST_HYDRIDE_A,
            "quantum_mev": q,
            "quantum_basis": "assumed",
        }
        for q in (37.0, 100.0)
    ]
    r, q = model.bond()
    rows.append(
        {
            "name": "D2",
            "kind": "free molecule",
            "distance_a": r,
            "quantum_mev": q,
            "quantum_basis": "curvature of the curve in cf.molecule",
        }
    )
    return rows


def _computed_screening(root: Path) -> dict[str, tuple[float, float]]:
    with open(root / "screened/response.csv", encoding="utf-8", newline="") as f:
        rows = highest_resolution(list(csv.DictReader(f)))
    return {
        r["material"]: (float(r["bulk_a"]), float(r["localfield_a"]))
        for r in rows
        if float(r["strain"]) == 0
    }


def materials(item: tuple[dict, dict]) -> list[dict]:
    """Both margins of one reference pair for several screening assumptions."""
    row, lengths = item
    density = model.pair_density_cm3()
    out = []
    for case, length in lengths.items():
        well = Well(row["distance_a"], row["quantum_mev"], length)
        out.append(
            {
                **row,
                "screening_case": case,
                "screening_a": length,
                **describe(well, model.settled(well), density),
            }
        )
    return out


def needs(row: dict) -> list[dict]:
    """What would have to change for one reference pair to pass each test."""
    density = model.pair_density_cm3()
    tests = {"power": lambda s: model.power_margin(s, density), "drive": model.drive_margin}
    family = Family(row["quantum_mev"], 0.2)
    solve = cache(lambda d: model.settled(family.well(d)))
    out = []
    for name, test in tests.items():
        d = model.outermost(lambda x: test(solve(x)), family.distances())
        length = model.required_screening(test, row["distance_a"], row["quantum_mev"])
        out.append(
            {
                **row,
                "criterion": name,
                "required_distance_at_0.2_a": d,
                "distance_factor": row["distance_a"] / d if d else None,
                "required_screening_a": length,
                "possible_without_repulsion": length is not None,
            }
        )
    return out


# Which gain can be trusted when the drive is weak


WEAK_CASES = {
    "TiD2": Well(2.22, 100.45, 0.2),
    "PdD": Well(2.8878, 37.0, 0.2),
    "short": Well(0.02, 100.0, 0.2),
}


def weak(name: str) -> list[dict]:
    s = model.spectrum(WEAK_CASES[name])
    runs = [replace(STANDARD, coupling=g) for g in (0.25, 0.04, 4e-3, 4e-4, 4e-5)]
    # drive_gain should not depend on where the window closes.
    runs += [replace(STANDARD, coupling=4e-4, ringdown=n) for n in (30, 120)]
    out = []
    for drive in runs:
        b = model.balance(s, drive)
        out.append(
            {
                "case": name,
                "coupling": drive.coupling,
                "ringdown_cycles": drive.ringdown,
                "log10_total_gain": b.total_gain,
                "window_gain": b.window_gain,
                "log10_drive_gain": b.drive_gain,
                "extra_ratio": b.extra_ratio,
                "work_ev": b.work_ev,
            }
        )
    return out


# How much the assumptions move the answer


VARIANTS = {
    "standard": {},
    "second pulse at 90 degrees": {"phase_deg": 90.0},
    "second pulse at 180 degrees": {"phase_deg": 180.0},
    "second pulse at 270 degrees": {"phase_deg": 270.0},
    "strongest drive accepted": {"coupling": 0.25, "steps_per_cycle": 80},
    "relaxation ten times slower": {"relaxation_fs": 1e4},
    "relaxation ten times faster": {"relaxation_fs": 100.0},
    "dephasing ten times faster": {"dephasing_fs": 50.0},
    "100 K": {"temperature_k": 100.0},
    "600 K": {"temperature_k": 600.0},
}
SENSITIVE = ((100.0, 0.2), (37.0, 0.01), (500.0, BARE))


def sensitivity(item: tuple[tuple[float, float], str]) -> list[dict]:
    key, variant = item
    family, drive = Family(*key), replace(STANDARD, **VARIANTS[variant])
    solve = cache(lambda d: model.settled(family.well(d), drive.temperature_k))
    grid = family.distances()
    density = model.pair_density_cm3()

    def power(pairs_cm3):
        return lambda d: model.power_margin(solve(d), pairs_cm3, drive.temperature_k)

    tests = [(variant, "drive", lambda d: model.drive_margin(solve(d), drive))]
    if variant == "standard" or variant.endswith(" K"):
        tests.append((variant, "power", power(density)))
    if variant == "standard":
        tests.append(("ten times fewer pairs", "power", power(density / 10)))
        tests.append(("ten times more pairs", "power", power(density * 10)))
    return [
        {
            "quantum_mev": family.quantum_mev,
            "screening_a": family.screening_a,
            "variant": name,
            "criterion": criterion,
            "distance_a": model.outermost(test, grid),
        }
        for name, criterion, test in tests
    ]


# Numerical checks


def check_wells(table: list[dict]) -> dict[str, Well]:
    """Crossings that stretch the solver in different directions, plus two anchors."""

    def at(q, length, criterion):
        family = Family(q, length)
        label = "bond" if q is None else q
        d = next(
            r["distance_a"]
            for r in table
            if (r["quantum_mev"], r["screening_a"], r["criterion"]) == (label, length, criterion)
        )
        return family.well(d)

    return {
        "reference PdD, -2% strain": Well(2.8300676124785427, 37.0, 0.2),
        "solver limit, 100 meV": Well(SOLVER_LIMIT_A, 100.0, 0.2),
        "solver limit, 500 meV": Well(SOLVER_LIMIT_A, 500.0, 0.2),
        "power, 100 meV": at(100.0, 0.2, "power"),
        "power, 10 eV, bare": at(10000.0, BARE, "power"),
        "power, shrinking bond, bare": at(None, BARE, "power"),
        "power, 37 meV, 0.01 Å": at(37.0, 0.01, "power"),
        "power, 25 meV, no repulsion": at(25.0, NONE, "power"),
        "power, 37 meV, no repulsion": at(37.0, NONE, "power"),
        "drive, 25 meV": at(25.0, 0.2, "drive"),
        "drive, 100 meV": at(100.0, 0.2, "drive"),
        "drive, 500 meV": at(500.0, 0.2, "drive"),
        "drive, 3 eV, bare": at(3000.0, BARE, "drive"),
        "drive, 10 eV, bare": at(10000.0, BARE, "drive"),
        "drive, shrinking bond, bare": at(None, BARE, "drive"),
        "drive, 37 meV, 0.01 Å": at(37.0, 0.01, "drive"),
    }


def numerical_checks(item: tuple[str, Well]) -> list[dict]:
    """Refine one input at a time, then all together, and compare a second solver."""
    name, well = item
    density = model.pair_density_cm3()
    n = len(model.settled(well).psi)
    dx = well.mesh(n)
    # (levels, step in Å, steps per cycle)
    settings = {
        "standard": (n, dx, 40),
        "half the radial step": (n, dx / 2, 40),
        "40% fewer levels": (3 * n // 5, dx, 40),
        "twice the levels": (2 * n, min(dx, well.mesh(2 * n)), 40),
        "80 steps per cycle": (n, dx, 80),
        "160 steps per cycle": (n, dx, 160),
        "all refined": (8 * n // 5, min(dx / 2, well.mesh(8 * n // 5)), 160),
    }
    solve = cache(lambda levels, step: model.spectrum(well, levels, step))
    rows = []
    base = None
    for change, (levels, step, cycle) in settings.items():
        s = solve(levels, step)
        b = model.balance(s, replace(STANDARD, steps_per_cycle=cycle))
        power = model.power_margin(s, density)
        base = base or (power, b.drive_gain)
        rows.append(
            {
                "case": name,
                "change": change,
                "distance_a": well.distance_a,
                "quantum_mev": well.quantum_mev,
                "screening_a": well.screening_a,
                "levels": levels,
                "dx_a": step,
                "steps_per_cycle": cycle,
                "log10_rate_s": b.passive_rate,
                "log10_total_gain": b.total_gain,
                "log10_drive_gain": b.drive_gain,
                "power_shift": power - base[0],
                "drive_shift": b.drive_gain - base[1],
                **b.diagnostics,
            }
        )
    s = solve(n, dx)
    for level in (0, 1, 2):
        energy, rate = checks.shoot(well, s, level)
        rows.append(
            {
                "case": name,
                "change": f"second solver, level {level}",
                "distance_a": well.distance_a,
                "quantum_mev": well.quantum_mev,
                "screening_a": well.screening_a,
                "log10_rate_s": rate,
                "power_shift": rate - float(s.log10_rates[level]),
                "energy_shift_ev": energy - float(s.energies_ev[level]),
            }
        )
    return rows


# Archived crystal calculations


def archive(root: Path) -> dict:
    """Shortest pair and fastest undriven rate among this project's 39 computed paths."""
    with open(root / "refined/paths.csv", encoding="utf-8", newline="") as f:
        names = {r["path"] for r in csv.DictReader(f)}
    lengths = {
        name: c.atoms.get_distance(*bond)
        for name, c, _, bond, _ in approach.paths()
        if name in names
    }
    if set(lengths) != names:
        raise ValueError("paths.csv and the crystal catalog disagree")
    with open(root / "refined/thermal.csv", encoding="utf-8", newline="") as f:
        rates = [
            (float(r["log10_rate_s"]), r["path"])
            for r in csv.DictReader(f)
            if r["mesh"] == "6"
            and r["quadrature"] == "finest"
            and r["case"] == LARGEST
            and float(r["temperature_k"]) == model.TEMPERATURE_K
        ]
    shortest = min(lengths, key=lengths.get)
    rate, fastest = max(rates)
    needed = -model.log10_power(0.0, model.pair_density_cm3())
    return {
        "paths": len(lengths),
        "shortest_path": shortest,
        "shortest_a": float(lengths[shortest]),
        "longest_a": float(max(lengths.values())),
        "fastest_path": fastest,
        "log10_fastest_rate_s": rate,
        "log10_needed_rate_s": needed,
        "decades_short": needed - rate,
    }


# Running and saving


def _digest(work: Callable) -> str:
    code = [Path(m.__file__).read_text("utf-8") for m in (pair, dynamics, crystals, model, checks)]
    code += [inspect.getsource(f) for f in (describe, work)]
    return hashlib.sha256("".join(code).encode()).hexdigest()[:12]


def _run(name: str, work: Callable, items: Iterable, jobs: int, store: Path) -> list[dict]:
    """Map work over items with resumption. Rows keep the order of items."""
    items = list(items)
    keys = [json.dumps(item, sort_keys=True, default=str) for item in items]
    path = store / f"{name}-{_digest(work)}.jsonl"
    done = {}
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            key, rows = json.loads(line)
            done[key] = rows
    todo = [(k, item) for k, item in zip(keys, items) if k not in done]
    print(f"{name}: {len(done)} finished, {len(todo)} to do", flush=True)
    if todo:
        with ProcessPoolExecutor(jobs) as pool, open(path, "a", encoding="utf-8") as out:
            futures = {pool.submit(work, item): key for key, item in todo}
            for i, future in enumerate(as_completed(futures), 1):
                rows = [{k: _number(v) for k, v in r.items()} for r in future.result()]
                done[futures[future]] = rows
                out.write(json.dumps([futures[future], rows]) + "\n")
                out.flush()
                print(f"  {i}/{len(todo)}  {futures[future][:90]}", flush=True)
    return [row for key in keys for row in done[key]]


def _save(path: Path, rows: list[dict]) -> None:
    columns = list(dict.fromkeys(k for r in rows for k in r))
    study.save_csv(path, [{k: r.get(k) for k in columns} for r in rows])


def build(out: Path, results: Path, jobs: int, store: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    store.mkdir(parents=True, exist_ok=True)

    _save(out / "weak_drive.csv", _run("weak", weak, WEAK_CASES, jobs, store))

    keys = [(q, length) for q in QUANTA_MEV for length in SCREENING_A]
    table = _run("crossings", crossings, keys, jobs, store)
    _save(out / "crossings.csv", table)

    computed = _computed_screening(results)
    known = references()
    items = []
    for row in known:
        lengths = {"trial": 0.2}
        if row["name"] in computed:
            bulk, local = computed[row["name"]]
            lengths |= {"computed, bulk": bulk, "computed, local field": local}
        beam = pair._COULOMB / BEAM_FIT_EV
        items.append((row, lengths | {"what-if, beam fit": beam, "no repulsion": NONE}))
    _save(out / "materials.csv", _run("materials", materials, items, jobs, store))
    # The three TiD1.5 orderings share the distance and quantum of TiD2.
    distinct = {(round(r["distance_a"], 6), r["quantum_mev"]): r for r in reversed(known)}
    _save(out / "needs.csv", _run("needs", needs, reversed(distinct.values()), jobs, store))

    items = [(key, v) for key in SENSITIVE for v in VARIANTS]
    _save(out / "sensitivity.csv", _run("sensitivity", sensitivity, items, jobs, store))

    items = list(check_wells(table).items())
    # Wells are dataclasses, so key each check by its name and inputs.
    _save(out / "checks.csv", _run("checks", numerical_checks, items, jobs, store))

    density = model.pair_density_cm3()
    study.save_json(
        out / "summary.json",
        {
            "pairs_cm3": density,
            "pairs_basis": "PdD deuteron density, each deuteron counted in one pair",
            "power_w_cm3": model.POWER_W_CM3,
            "needed_rate_s": 10.0 ** -model.log10_power(0.0, density),
            "temperature_k": model.TEMPERATURE_K,
            "coupling": STANDARD.coupling,
            "scope_ratio": model.SCOPE_RATIO,
            "shortest_distance_searched_a": model.SHORTEST_A,
            "computed_screening_min_a": min(min(v) for v in computed.values()),
            "computed_screening_max_a": max(max(v) for v in computed.values()),
            "archive": archive(results),
            "scope": "Model output. No material is shown to reach these distances or lengths.",
        },
    )


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/required"))
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--store", type=Path, default=Path("run/required"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    build(args.out, args.results, args.jobs, args.store)


if __name__ == "__main__":
    main()
