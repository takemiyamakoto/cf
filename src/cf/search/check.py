"""Independent checks of the structures that Makoto Learn found.

Run one kind at a time, or several at once in separate processes:
  profile   the found cells with the pair pushed to other spacings
  strict    the found cells with finer electronic settings
  turned    the found cells with the pair along a instead of c
  random    the same number of calls spent on random structures
  pressed   finer settings again, for everything that decides the order at 200 GPa
"""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import numpy as np

from .cells import EV_A3_GPA, Engine, Point, Settings, allowed, best_known, read_energies
from .reference import METAL_A3, SQUEEZED, metal, molecule
from .run import HOSTS, axes, point

STRICT = Settings(mesh=5, cutoff_ry=56, density_ry=580)
PROFILE = (0.15, 0.20, 0.25, 0.50)
PRESSED_GPA, PRESSED_STEP = 200.0, 0.4  # pressure, and 1/Å between momentum points


def found(out, spacing, pressure=0.0):
    """Best calculated structures by metal, whichever search they came from."""
    out = Path(out)
    rows = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    return {h: best_known(rows, h, spacing, pressure)[1] for h in HOSTS}


def turned(p: Point):
    """The same cell with the pair along the a axis."""
    atoms = p.atoms()
    middle = atoms.positions[-2:].mean(axis=0)
    atoms.positions[-2:] = middle + np.array([[-0.5, 0, 0], [0.5, 0, 0]]) * p.spacing
    return atoms


def spaced(atoms, step):
    """Momentum points along each axis of a cell, no further apart than `step` in 1/Å."""
    lengths = 2 * np.pi * np.linalg.norm(atoms.cell.reciprocal().array, axis=1)
    return tuple(int(n) for n in np.maximum(1, np.ceil(lengths / step)))


def pressed(out):
    """The best cells, deuterium at rest and the bare metals at 200 GPa, on fine meshes.

    A compressed cell needs more momentum points than the 5³ of the other checks.
    """
    rows = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    cells = [("pressed", h, s) for s in (0.35, 0.75) for h in ("", *HOSTS)]
    for label, host, spacing in cells:
        atoms = best_known(rows, host, spacing, PRESSED_GPA)[1].atoms()
        yield label, host, spacing, atoms, replace(STRICT, mesh=spaced(atoms, PRESSED_STEP)), False
    for host, volume in METAL_A3.items():
        for k in SQUEEZED:
            atoms = metal(host, k * volume)
            settings = replace(STRICT, mesh=spaced(atoms, PRESSED_STEP))
            yield "pressed metal", host, round(k * volume, 6), atoms, settings, False
    for spacing in (0.35, 0.75):
        yield "pressed gas", "", spacing, molecule(spacing), replace(STRICT, mesh=1), True


def tasks(kind, out, budget, seed):
    """Yield label, host, spacing, cell, settings and whether the cell is a lone molecule."""
    if kind == "random":
        rng = np.random.default_rng(seed)
        for host in ("Ti", "Pd"):
            left = budget
            while left:
                p = point(host, 0.35, [int(rng.integers(0, n + 1)) for *_, n in axes(host)])
                left -= 1  # a rejected cell uses up a call, as it does in the search
                if allowed(p):
                    yield "random", host, 0.35, p.atoms(), Settings(), False
        return
    if kind == "pressed":
        yield from pressed(Path(out))
        return
    for spacing in (0.35, 0.75):
        for host, p in found(out, spacing).items():
            if kind == "profile" and spacing == 0.35:
                for s in PROFILE:
                    yield "profile", host, s, replace(p, spacing=s).atoms(), Settings(), False
            elif kind == "turned":
                yield "turned", host, spacing, turned(p), Settings(), False
            elif kind == "strict":
                yield "strict", host, spacing, p.atoms(), STRICT, False
        if kind == "strict":
            yield "strict", "", spacing, molecule(spacing), replace(STRICT, mesh=1), True
    if kind == "strict":
        for host, volume in METAL_A3.items():
            settings = replace(STRICT, mesh=9)
            yield "strict metal", host, 0.0, metal(host, volume), settings, False


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind", choices=("profile", "strict", "turned", "random", "pressed"))
    p.add_argument("--pw", required=True)
    p.add_argument("--pseudo", required=True)
    p.add_argument("--out", default="results/structure_search")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--budget", type=int, default=40)
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args(argv)
    out = Path(args.out)
    (out / "checks").mkdir(parents=True, exist_ok=True)
    engine = Engine(args.pw, args.pseudo, out / "checks" / f"{args.kind}_energies.csv")

    def job(t):
        label, host, spacing, atoms, settings, isolated = t
        try:
            e = engine.energy(atoms, settings, label=f"{label} {host}", isolated=isolated)
        except RuntimeError as error:
            e = None
            print(f"{label} {host} s={spacing}: {error}", flush=True)
        else:
            print(f"{label:12} {host:2} s={spacing:.2f} {e:.4f}", flush=True)
        row = {"label": label, "host": host, "spacing_a": spacing, "energy_ev": e}
        if label == "pressed" and e is not None:
            row["enthalpy_ev"] = e + PRESSED_GPA * EV_A3_GPA * atoms.get_volume()
        return row

    with ThreadPoolExecutor(args.jobs) as pool:
        rows = list(pool.map(job, tasks(args.kind, out, args.budget, args.seed)))
    path = out / "checks" / f"{args.kind}.json"
    path.write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
