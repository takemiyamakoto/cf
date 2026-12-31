"""Compare the larger cells with deuterium alone and write the tables.

A cell saves energy when it costs less than its metals plus squeezed free D2 molecules. Two
starting points are used for the metals: each one pure, and the best two-metal cell without
deuterium. The second leaves out the energy that two metals release by joining each other,
which a pair cannot use to come closer. Savings are per D pair.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from ase import Atoms
from ase.io import write

from .cells import EV_A3_GPA
from .larger_check import ONE
from .larger_run import METHODS, PRESSURES, SPACING, cases, label
from .reference import METAL_A3
from .report import enthalpy, load

REST = 0.75


def save_table(path, rows):
    with Path(path).open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class Balance:
    """Energy of the separate parts: metals, or their best alloy, and squeezed pairs."""

    def __init__(self, gas, metals, rest, alloys):
        self.gas, self.metals, self.rest, self.alloys = gas, metals, rest, alloys

    def saved(self, h, hosts, pairs, pressure, *, alloy=False):
        parts = sum(enthalpy(self.metals[m], pressure)[0] for m in hosts)
        if alloy and hosts:
            parts = min(parts, self.alloys["".join(hosts), pressure])
        pair = self.rest[pressure] + self.gas[SPACING] - self.gas[REST]
        return (parts + pairs * pair - h) / pairs


def coarse(out):
    """Energy balance at the settings of the searches."""
    rows = load(ONE / "reference.json")
    gas = {r["x"]: r["energy_ev"] for r in rows if r["label"] == "D2"}
    metals = {
        m: [(r["x"], r["energy_ev"]) for r in rows if r["label"] == f"{m} metal"] for m in METAL_A3
    }
    # These cells use the same cutoffs and the same distance between momentum points.
    rested = [r["middle_ev"] for r in load(ONE / "checks" / "runners_rest.json")]
    rest = {0.0: gas[REST], 200.0: min(h for h in rested if h is not None)}
    alloys = {}
    for r in load(out / "checks" / "alloys.json"):
        key = "".join(r["hosts"]), r["pressure_gpa"]
        alloys[key] = min(alloys.get(key, 1e9), r["enthalpy_ev"])
    return Balance(gas, metals, rest, alloys)


def fine(out):
    """The same balance with finer settings, and the enthalpies of the relaxed cells."""
    rows = load(out / "checks" / "strict.json")
    gas = {r["name"]: r["energy_ev"] for r in rows if r["kind"] == "gas"}
    metals = {m: [] for m in METAL_A3}
    cells = {}
    for r in rows:
        if r["kind"] == "metal":
            metals[r["name"]].append((r["volume"], r["energy_ev"]))
        elif r["kind"] == "cell":
            cells[r["name"]] = r["energy_ev"] + r["pressure_gpa"] * EV_A3_GPA * r["volume"]
    alloys = {
        (name.split("_")[1], float(name.split("_")[2][:-3])): h
        for name, h in cells.items()
        if name.startswith("alloy_")
    }
    rest = {0.0: gas[REST], 200.0: cells["D_rest_200GPa"]}
    return Balance(gas, metals, rest, alloys), cells


def table(out):
    """One row for each case, from the first search to the final energy."""
    out = Path(out)
    before, (after, cells) = coarse(out), fine(out)
    seeds, relaxed = load(out / "checks" / "seeds.json"), load(out / "checks" / "relax.json")
    rows = []

    def low(items, name):
        return min((r["enthalpy_ev"] for r in items if r["case"] == name), default=None)

    def gained(name, pairs):
        best = min((r for r in relaxed if r["case"] == name), key=lambda r: r["enthalpy_ev"])
        return round((best["from_ev"] - best["enthalpy_ev"]) / pairs, 2)

    def add(name, hosts, pairs, pressure, found):
        def coarse_saving(h):
            return None if h is None else round(before.saved(h, hosts, pairs, pressure), 2)

        if name not in cells:
            return
        rows.append(
            {
                "case": name,
                "metals": "-".join(hosts) or "none",
                "metal_atoms": len(hosts),
                "pairs": pairs,
                "pressure_gpa": pressure,
                **{f"{k}_ev": coarse_saving(h) for k, h in found.items()},
                "relaxing_gained_ev": gained(name, pairs),
                "saved_ev": round(after.saved(cells[name], hosts, pairs, pressure), 2),
                "saved_from_alloy_ev": round(
                    after.saved(cells[name], hosts, pairs, pressure, alloy=len(hosts) == 2), 2
                ),
            }
        )

    for pressure in PRESSURES:
        for host in ("", *METAL_A3):
            name = f"{host or 'D'}_one_{pressure:.0f}GPa"
            nothing = dict.fromkeys((*METHODS, "seed"))
            add(name, (host,) if host else (), 1, pressure, nothing)
        for hosts, pairs in cases():
            name = label(hosts, pairs, pressure)
            found = {}
            for method in METHODS:
                path = out / "searches" / f"{name}_{method}.json"
                found[method] = load(path)["enthalpy_ev"] if path.exists() else None
            add(name, hosts, pairs, pressure, {**found, "seed": low(seeds, name)})
    return rows


def summary(rows):
    facts = {}
    for pressure in PRESSURES:
        here = [r for r in rows if r["pressure_gpa"] == pressure]
        alone = max((r for r in here if not r["metal_atoms"]), key=lambda r: r["saved_ev"])
        one = max((r for r in here if r["metal_atoms"] == 1), key=lambda r: r["saved_ev"])
        two = [r for r in here if r["metal_atoms"] == 2]
        top = {k: max(two, key=lambda r: r[k]) for k in ("saved_ev", "saved_from_alloy_ev")}
        facts[f"{pressure:.0f}gpa"] = {
            "deuterium_alone_ev": alone["saved_ev"],
            "deuterium_alone_case": alone["case"],
            "best_one_metal": one["metals"],
            "best_one_metal_ev": one["saved_ev"],
            "best_larger": top["saved_ev"]["case"],
            "best_larger_ev": top["saved_ev"]["saved_ev"],
            "best_larger_from_alloy": top["saved_from_alloy_ev"]["case"],
            "best_larger_from_alloy_ev": top["saved_from_alloy_ev"]["saved_from_alloy_ev"],
            "larger_minus_alone_ev": round(
                top["saved_from_alloy_ev"]["saved_from_alloy_ev"] - alone["saved_ev"], 2
            ),
        }
    return facts


def export(out):
    """CIF file of the best relaxed cell in each case. H marks deuterium."""
    out = Path(out)
    (out / "structures").mkdir(exist_ok=True)
    best = {}
    for r in load(out / "checks" / "relax.json"):
        if r["case"] not in best or r["enthalpy_ev"] < best[r["case"]]["enthalpy_ev"]:
            best[r["case"]] = r
    for name, r in best.items():
        s = r["structure"]
        atoms = Atoms(s["symbols"], positions=s["positions"], cell=s["cell"], pbc=True)
        write(out / "structures" / f"{name}.cif", atoms, format="cif")


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default="results/larger_cells")
    out = Path(p.parse_args(argv).out)
    rows = table(out)
    save_table(out / "cells.csv", rows)
    facts = summary(rows)
    (out / "summary.json").write_text(json.dumps(facts, indent=1) + "\n")
    export(out)
    for r in rows:
        print(*r.values(), sep="\t")
    print(json.dumps(facts, indent=1))


if __name__ == "__main__":
    main()
