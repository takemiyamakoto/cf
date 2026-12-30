"""Energies that the search is measured against: free D2, bare metals and known hydrides."""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from ase import Atoms

from .. import qe
from ..crystals import catalog
from .cells import Engine, Settings

GAS = (0.15, 0.20, 0.25, 0.35, 0.50, 0.75)
BOX_A = 8.0
# Volume per atom of the elements near ambient conditions, in Å³.
METAL_A3 = {"Pd": 14.7, "Ti": 17.6, "Zr": 23.3, "Y": 33.0}
SCALES = (0.94, 1.0, 1.06, 1.12)
SQUEEZED = (0.35, 0.4, 0.5, 0.6, 0.7, 0.8)  # further metal volumes, for 200 GPa
HYDRIDES = {"Ti": "TiD2", "Zr": "ZrD2", "Y": "YD2"}


def molecule(spacing):
    x = np.full((2, 3), BOX_A / 2)
    x[:, 2] += (-spacing / 2, spacing / 2)
    return Atoms("H2", positions=x, cell=np.eye(3) * BOX_A, pbc=True)


def metal(host, volume):
    a = (4 * volume) ** (1 / 3)
    return Atoms(host, cell=a / 2 * (1 - np.eye(3)), pbc=True)


def tasks():
    for s in GAS:
        yield "D2", s, molecule(s), Settings(mesh=1), True
    for host, volume in METAL_A3.items():
        for k in SQUEEZED + SCALES:
            yield f"{host} metal", volume * k, metal(host, volume * k), Settings(mesh=5), False
    cells = catalog()
    for host, name in HYDRIDES.items():
        for k in SCALES:
            atoms = qe.primitive(cells[name].strained(k ** (1 / 3) - 1))
            yield f"{host} hydride", atoms.get_volume(), atoms, Settings(), False


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pw", required=True)
    p.add_argument("--pseudo", required=True)
    p.add_argument("--out", default="results/structure_search")
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args(argv)
    engine = Engine(args.pw, args.pseudo, Path(args.out) / "reference_energies.csv")

    def job(t):
        label, x, atoms, settings, isolated = t
        e = engine.energy(atoms, settings, label=label, isolated=isolated)
        print(f"{label:12} {x:8.3f} {e:14.4f}", flush=True)
        return {"label": label, "x": round(float(x), 6), "energy_ev": e}

    with ThreadPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(job, tasks()))
    (Path(args.out) / "reference.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
