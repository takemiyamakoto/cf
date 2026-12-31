"""Look for better 200 GPa cells that the coarse momentum mesh of the search ranked too low.

The search kept one best cell per structure on a 3³ mesh, which can be wrong by more than an
eV. This check takes clearly different cells from everything the search calculated, repeats
them on a denser mesh, and gives the lowest few of each kind the fine settings of
`cf.search.check pressed`. Run it with `--rest` as well: every saving is counted from pure
deuterium at rest, whose best cell was also chosen on the coarse mesh.
"""

from __future__ import annotations

import argparse
import fcntl
import itertools
import json
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import astuple, replace
from pathlib import Path

import numpy as np

from .cells import EV_A3_GPA, Engine, Point, Settings, best_known, read_energies
from .check import PRESSED_GPA, PRESSED_STEP, STRICT, spaced
from .run import HOSTS

CLOSE, REST = 0.35, 0.75  # Å between the deuterons
MIDDLE_STEP = 0.6  # 1/Å between momentum points
WINDOW_EV = 3.0  # cells further above the best coarse one are left out
APART = 1.0  # cells closer than this in `distance` count as the same structure


def distance(p, q):
    """How different two cells of one structure are. One unit is 8% in volume, 15% in c/a or
    a tenth of a cell edge in the place of the pair, whichever is largest."""
    shape = max(abs(np.log(p.volume / q.volume)) / 0.08, abs(np.log(p.ratio / q.ratio)) / 0.15)
    if not p.host:
        return shape  # without a metal the pair can sit anywhere
    a, b = np.array([p.x, p.y, p.z]), np.array([q.x, q.y, q.z])
    moves = []
    for signs in itertools.product((1, -1), repeat=3):
        for order in ((0, 1, 2), (1, 0, 2)):
            for shift in (0.0, 0.5):
                d = a - (b * signs)[list(order)] - shift
                moves.append(np.abs(d - np.round(d)).max())
    return max(shape, min(moves) / 0.1)


def different(rows, host, most, spacing=CLOSE, window=WINDOW_EV):
    """Up to `most` clearly different cells at 200 GPa as (coarse enthalpy, Point), best first."""
    ranked = sorted(
        (
            best_known([r], host, spacing, PRESSED_GPA)[:2]
            for r in rows
            if r["host"] == host and abs(r["spacing"] - spacing) < 1e-3
        ),
        key=lambda t: t[0],
    )
    chosen = []
    for h, p in ranked:
        if len(chosen) == most or h > ranked[0][0] + window:
            break
        if all(distance(p, q) > APART for _, q in chosen):
            chosen.append((h, p))
    return chosen


def refined(out):
    """The cheapest cell at 200 GPa by fine settings, as {(metal, spacing): (enthalpy, Point)}.

    It covers the best coarse cell of each kind and the runners-up that were recalculated.
    """
    checks = Path(out) / "checks"
    rows = read_energies(Path(out) / "energies.csv", checks / "random_energies.csv")
    best = {}
    for r in json.loads((checks / "pressed.json").read_text()):
        if r["label"] == "pressed" and r["energy_ev"] is not None:
            p = best_known(rows, r["host"], r["spacing_a"], PRESSED_GPA)[1]
            best[r["host"], r["spacing_a"]] = r["enthalpy_ev"], p
    for name, spacing in (("runners", CLOSE), ("runners_rest", REST)):
        if not (checks / f"{name}.json").exists():
            continue
        for r in json.loads((checks / f"{name}.json").read_text()):
            kind, h = (r["host"], spacing), r["fine_ev"]
            if h is not None and (kind not in best or h < best[kind][0]):
                best[kind] = h, Point(*kind, *(r[k] for k in ("volume", "ratio", "x", "y", "z")))
    return best


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pw", required=True)
    p.add_argument("--pseudo", required=True)
    p.add_argument("--out", default="results/structure_search")
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--most", type=int, default=30, help="cells per structure on the middle mesh")
    p.add_argument("--fine", type=int, default=3, help="cells per structure on fine settings")
    p.add_argument("--rest", action="store_true", help="deuterium at rest instead")
    args = p.parse_args(argv)
    out, name = Path(args.out), "runners_rest" if args.rest else "runners"
    hosts, spacing = (("",), REST) if args.rest else (("", *HOSTS), CLOSE)
    # A second copy waits here and then reuses the saved energies, so no cell is solved twice.
    fcntl.flock(os.open(out / "checks", os.O_RDONLY), fcntl.LOCK_EX)
    engine = Engine(args.pw, args.pseudo, out / "checks" / f"{name}_energies.csv")
    rows = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    chosen = [(h, *c) for h in hosts for c in different(rows, h, args.most, spacing)]

    def enthalpy(label, point, base, step):
        atoms = point.atoms()
        try:
            e = engine.energy(
                atoms, replace(base, mesh=spaced(atoms, step)), label=f"{label} {point.host}"
            )
        except RuntimeError as error:
            print(f"{label} {point.host}: {error}", flush=True)
            return None
        h = e + PRESSED_GPA * EV_A3_GPA * atoms.get_volume()
        print(f"{label:6} {point.host:2} {h:.4f}", flush=True)
        return h

    with ThreadPoolExecutor(args.jobs) as pool:
        middle = list(pool.map(lambda c: enthalpy("middle", c[2], Settings(), MIDDLE_STEP), chosen))
        table = [
            {
                "host": host,
                "coarse_rank": sum(c[0] == host for c in chosen[:n]) + 1,
                "coarse_ev": coarse,
                "middle_ev": h,
                "fine_ev": None,
                **dict(zip(("volume", "ratio", "x", "y", "z"), astuple(point)[2:7], strict=True)),
            }
            for n, ((host, coarse, point), h) in enumerate(zip(chosen, middle, strict=True))
        ]
        best = []
        for host in hosts:
            done = [n for n, r in enumerate(table) if r["host"] == host and r["middle_ev"]]
            best += sorted(done, key=lambda n: table[n]["middle_ev"])[: args.fine]
        fine = pool.map(lambda n: enthalpy("fine", chosen[n][2], STRICT, PRESSED_STEP), best)
        for n, h in zip(best, fine, strict=True):
            table[n]["fine_ev"] = h
    (out / "checks" / f"{name}.json").write_text(json.dumps(table, indent=1) + "\n")


if __name__ == "__main__":
    main()
