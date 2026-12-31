"""Turn the search results into energies saved, energies needed and fusion rates."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from ase.io import write
from scipy.interpolate import CubicSpline

from ..energy import gap
from . import closeness
from .cells import EV_A3_GPA, best_known, read_energies
from .reference import METAL_A3
from .runners import refined

PRESSURES, SPACINGS = (0.0, 200.0), (0.35, 0.75)
NAMES = {"": "deuterium alone", "Pd": "PdD2", "Ti": "TiD2", "Zr": "ZrD2", "Y": "YD2"}


def load(path):
    return json.loads(Path(path).read_text())


def enthalpy(points, pressure):
    """Lowest E + PV of a volume scan, from a spline in V^(-2/3), and its volume."""
    v, e = np.array(sorted(points, reverse=True)).T
    curve = CubicSpline(v ** (-2 / 3), e)
    fine = np.linspace(v.min(), v.max(), 8001)
    h = curve(fine ** (-2 / 3)) + pressure * EV_A3_GPA * fine
    k = int(np.argmin(h))
    if k in (0, len(fine) - 1):
        raise ValueError(f"volume scan does not enclose the minimum at {pressure} GPa")
    return float(h[k]), float(fine[k])


def need_per_pair():
    """Fusions per second per pair for 1 W/cm³ at the PdD deuterium density."""
    return gap.pair_rate_for_power(1.0, gap.pair_density_cm3())


def headline(saved):
    """The best structure and the best metal, from savings by structure, and the rate it gives."""
    best = max(saved, key=saved.get)
    metal = max((name for name in saved if name != NAMES[""]), key=saved.get)
    e = saved[best]
    return {
        "structure": best,
        "best_metal": metal,
        "best_metal_saves_ev": saved[metal],
        "saved_ev": e,
        "energy_needed_ev": round(closeness.energy_for_rate(need_per_pair(), -e), 1),
        "log10_rate_at_energy_ev": {
            str(x): round(closeness.log10_rate(x, -e), 1) for x in (1, 10, 100)
        },
    }


def summary(out):
    """Best calculated structure for each metal, spacing and pressure, and what it implies."""
    out = Path(out)
    reference = load(out / "reference.json")
    gas = {r["x"]: r["energy_ev"] for r in reference if r["label"] == "D2"}
    metals = {
        h: [(r["x"], r["energy_ev"]) for r in reference if r["label"] == f"{h} metal"]
        for h in METAL_A3
    }
    cells = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    rows = []
    for pressure in PRESSURES:
        # Deuterium at rest: the free molecule, or the best pure deuterium cell under pressure.
        rest = gas[0.75] if pressure == 0 else best_known(cells, "", 0.75, pressure)[0]
        for spacing in SPACINGS:
            for host in ("", *METAL_A3):
                h, p, count = best_known(cells, host, spacing, pressure)
                metal = enthalpy(metals[host], pressure)[0] if host else 0.0
                saved = metal + rest + gas[spacing] - gas[0.75] - h
                rows.append(
                    {
                        "structure": NAMES[host],
                        "pressure_gpa": pressure,
                        "spacing_a": spacing,
                        "saved_ev": round(saved, 2),
                        "pair_energy_ev": round(
                            float(closeness.pair_energy([spacing], -saved)[0]), 2
                        ),
                        "structures_calculated": count,
                        **{k: getattr(p, k) for k in ("volume", "ratio", "x", "y", "z")},
                    }
                )
    rate = need_per_pair()
    free = closeness.energy_for_rate(rate)
    facts = {
        "structures_calculated": len(cells),
        "rate_needed_per_pair_s": rate,
        "energy_needed_free_ev": round(free, 1),
        "closest_approach_needed_a": round(closeness.turning_point(free), 4),
    }
    for pressure in PRESSURES:
        facts[f"best_{pressure:.0f}gpa"] = headline(
            {
                r["structure"]: r["saved_ev"]
                for r in rows
                if r["spacing_a"] == min(SPACINGS) and r["pressure_gpa"] == pressure
            }
        )
    if (out / "checks" / "pressed.json").exists():
        facts["best_200gpa_finer_settings"] = headline(
            {name: saved for name, s, saved in pressed(out) if s == min(SPACINGS)}
        )
    return rows, facts


def checks(out):
    """The same savings from finer settings, a turned pair, other spacings and random search."""
    out = Path(out)
    reference = load(out / "reference.json")
    gas = {r["x"]: r["energy_ev"] for r in reference if r["label"] == "D2"}
    metals = {
        h: enthalpy([(r["x"], r["energy_ev"]) for r in reference if r["label"] == f"{h} metal"], 0)[
            0
        ]
        for h in METAL_A3
    }
    strict = load(out / "checks" / "strict.json")
    fine_gas = {r["spacing_a"]: r["energy_ev"] for r in strict if not r["host"]}
    fine_metal = {r["host"]: r["energy_ev"] for r in strict if r["label"] == "strict metal"}
    rows = []
    for kind in ("strict", "turned", "profile"):
        for r in load(out / "checks" / f"{kind}.json"):
            host, s = r["host"], r["spacing_a"]
            if r["label"] != kind or not host or r["energy_ev"] is None:
                continue
            metal, pair = (fine_metal, fine_gas) if kind == "strict" else (metals, gas)
            saved = metal[host] + pair[s] - r["energy_ev"]
            rows.append((kind, NAMES[host], s, round(saved, 2)))
    trials = load(out / "checks" / "random.json")
    for host in dict.fromkeys(r["host"] for r in trials):
        e = min(r["energy_ev"] for r in trials if r["host"] == host and r["energy_ev"] is not None)
        rows.append(("random", NAMES[host], 0.35, round(metals[host] + gas[0.35] - e, 2)))
        learned = load(out / "searches" / f"{host}_0.35A_0GPa_standard.json")["enthalpy_ev"]
        rows.append(("learn", NAMES[host], 0.35, round(metals[host] + gas[0.35] - learned, 2)))
    if (out / "checks" / "pressed.json").exists():
        rows += [("200 GPa, finer settings", *r) for r in pressed(out)]
    return rows


def pressed(out):
    """Savings at 200 GPa from fine settings only, as (structure, spacing, eV) rows.

    Each kind counts its cheapest cell, whether the search or the recheck of runners-up put it
    first, and the same goes for the deuterium at rest that every saving is counted from.
    """
    rows = load(Path(out) / "checks" / "pressed.json")
    gas = {r["spacing_a"]: r["energy_ev"] for r in rows if r["label"] == "pressed gas"}
    cells = {kind: h for kind, (h, _) in refined(out).items()}
    metals = {"": 0.0}
    for host in METAL_A3:
        scan = [
            (r["spacing_a"], r["energy_ev"])  # this column holds the volume of a bare metal
            for r in rows
            if r["label"] == "pressed metal" and r["host"] == host and r["energy_ev"] is not None
        ]
        metals[host] = enthalpy(scan, PRESSURES[1])[0]
    rest = cells["", 0.75]
    return [
        (NAMES[host], s, round(metals[host] + rest + gas[s] - gas[0.75] - h, 2))
        for (host, s), h in cells.items()
    ]


def export(out):
    """Write the best cells at the closest spacing as CIF files. H marks deuterium.

    At 200 GPa the fine settings choose the cell, because the search mesh is too coarse there.
    """
    out = Path(out)
    cells = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    (out / "structures").mkdir(exist_ok=True)
    for pressure in PRESSURES:
        for host in ("", *METAL_A3):
            _, p, _ = best_known(cells, host, min(SPACINGS), pressure)
            if pressure and (out / "checks" / "pressed.json").exists():
                p = refined(out)[host, min(SPACINGS)][1]
            name = f"{host or 'D'}_{pressure:.0f}GPa.cif"
            write(out / "structures" / name, p.atoms(), format="cif")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default="results/structure_search")
    args = p.parse_args(argv)
    rows, facts = summary(args.out)
    with (Path(args.out) / "structures.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (Path(args.out) / "summary.json").write_text(json.dumps(facts, indent=1) + "\n")
    with (Path(args.out) / "checks.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("check", "structure", "spacing_a", "saved_ev"))
        writer.writerows(checks(args.out))
    export(args.out)
    for r in rows:
        print(*r.values(), sep="\t")
    print(json.dumps(facts, indent=1))


if __name__ == "__main__":
    main()
