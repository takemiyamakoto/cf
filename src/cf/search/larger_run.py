"""Search cells with two metal atoms, giving Makoto Learn and random search equal calls.

Each method first tries `--wide` cells anywhere in a large box, then `--near` cells in a small
box around its own best one. A rejected cell uses up a call in both.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np

from . import learn
from .cells import EV_A3_GPA, Engine, Settings
from .larger import BODY, Larger, allowed, mesh
from .run import CAP, HOSTS, SHIFT

SPACING = 0.35
PRESSURES = (0.0, 200.0)
# Volumes of the best one-metal cells in Å³. The box spans a range around their sum.
VOLUMES = {
    0.0: {"Pd": 31.6, "Ti": 23.6, "Zr": 30.6, "Y": 46.0, "": 12.9},
    200.0: {"Pd": 13.9, "Ti": 12.3, "Zr": 15.5, "Y": 15.4, "": 3.2},
}
RANGE = {0.0: (0.55, 1.35), 200.0: (0.65, 1.50)}
RATIO = (0.50, 0.02, 130)
HALF, FULL = (0.0, 0.02, 25), (0.0, 0.02, 49)
METHODS = ("learn", "random")


def cases():
    """Every pair of metals with one or two D pairs, and deuterium alone with two."""
    yield from (((), 2),)
    for hosts in combinations_with_replacement(HOSTS, 2):
        yield from ((hosts, 1), (hosts, 2))


def label(hosts, pairs, pressure):
    return f"{''.join(hosts) or 'D'}_{pairs}_{pressure:.0f}GPa"


def axes(hosts, pairs, pressure):
    """Integer axes: volume, shape, second metal and pair centres.

    Mirror planes let the second metal stay in one eighth of the cell. Without metals the
    first pair marks the corner and the second takes that place.
    """
    middle = sum(VOLUMES[pressure][h] for h in hosts or ("", ""))
    lo, hi = (round(k * middle, 1) for k in RANGE[pressure])
    centres = [HALF] * 3 + [FULL] * 3 * pairs if hosts else [HALF] * 3
    return [(lo, 0.2, round((hi - lo) / 0.2)), RATIO, *centres]


def point(hosts, pairs, box, integers) -> Larger:
    v = [round(lo + step * n, 6) for (lo, step, _), n in zip(box, integers)]
    if not hosts:
        return Larger((), SPACING, v[0], v[1], ((0.0, 0.0, 0.0), tuple(v[2:5])))
    centres = tuple(tuple(v[5 + 3 * n : 8 + 3 * n]) for n in range(pairs))
    return Larger(hosts, SPACING, v[0], v[1], centres, tuple(v[2:5]))


def around(p: Larger):
    """A small box with finer steps, centred on a known cell."""
    width = max(1.0, 0.08 * p.volume)
    free = [*(p.second if p.hosts else ()), *np.ravel(p.centres if p.hosts else p.centres[1:])]
    return [
        (round(p.volume - width, 3), round(width / 20, 4), 40),
        (max(0.4, round(p.ratio - 0.3, 6)), 0.02, 30),
        *((round(float(x) - 0.12, 6), 0.01, 24) for x in free),
    ]


def guess(maxes, budget, cost, seed):
    """Random search with the interface of `learn.minimize`."""
    rng = np.random.default_rng(seed)
    tried = []
    for _ in range(budget):
        x = tuple(int(rng.integers(0, n + 1)) for n in maxes)
        tried.append((cost(x), x))
    return min(tried)


def enthalpy(engine, p: Larger, pressure, note=""):
    return engine.energy(p.atoms(), Settings(mesh=mesh(p)), label=note) + (
        pressure * EV_A3_GPA * p.volume
    )


def search(engine, exe, hosts, pairs, pressure, method, wide, near, out):
    """One method on one case. Calculated energies are reused, so a stopped run resumes."""
    name = label(hosts, pairs, pressure)
    path = Path(out) / "searches" / f"{name}_{method}.json"
    if path.exists():
        saved = json.loads(path.read_text())
        if [s["budget"] for s in saved["stages"]] == [wide, near]:
            return saved
    seed = int(hashlib.sha256(name.encode()).hexdigest()[:8], 16)
    zero, best, stages = None, None, []
    for budget in (wide, near):
        box = axes(hosts, pairs, pressure) if best is None else around(best[1])
        if zero is None:
            # Any fixed energy near the answers works as the origin of the integer costs.
            middle = [n // 2 for *_, n in box]
            middle[2:] = [round(n * f) for (*_, n), f in zip(box[2:], (*BODY, 0.5, 0, 0.25) * 2)]
            for scale in (1.0, 1.15, 1.35):
                p = point(hosts, pairs, box, middle)
                p = Larger(p.hosts, 0.75, p.volume * scale, 1.4, p.centres, p.second)
                try:
                    zero = enthalpy(engine, p, pressure, "zero")
                    break
                except RuntimeError:
                    continue
        trace = {"rejected": 0, "failed": 0, "costs": []}

        def cost(integers):
            p, value = point(hosts, pairs, box, integers), CAP
            if not allowed(p):
                trace["rejected"] += 1
            else:
                try:
                    h = enthalpy(engine, p, pressure, name)
                    value = min(CAP, max(0, round(1000 * (h - zero)) + SHIFT))
                except RuntimeError:
                    trace["failed"] += 1
            trace["costs"].append(value)
            return value

        tops = [n for *_, n in box]
        if method == "learn":
            low, where = learn.minimize(exe, tops, budget, cost)
        else:
            low, where = guess(tops, budget, cost, seed + len(stages))
        costs = trace.pop("costs")
        stages.append(
            {
                "budget": budget,
                **trace,
                "box": box,
                "best_after": [min(costs[: n + 1]) - SHIFT for n in range(len(costs))],
            }
        )
        if low < CAP and (best is None or low < best[0]):
            best = low, point(hosts, pairs, box, where)
        if best is None:
            raise RuntimeError(f"no valid cell found for {name} by {method}")
    record = {
        "case": name,
        "hosts": hosts,
        "pairs": pairs,
        "pressure_gpa": pressure,
        "method": method,
        "enthalpy_ev": round((best[0] - SHIFT) / 1000 + zero, 6),
        "calculated": wide + near - sum(s["rejected"] + s["failed"] for s in stages),
        "point": best[1].__dict__,
        "zero_ev": zero,
        "stages": stages,
    }
    path.write_text(json.dumps(record, indent=1) + "\n")
    return record


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pw", required=True, help="pw.x executable")
    p.add_argument("--pseudo", required=True, help="folder with the pinned pseudopotentials")
    p.add_argument("--out", default="results/larger_cells")
    p.add_argument("--only", nargs="+", help="case names such as PdY_2_200GPa")
    p.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    p.add_argument("--wide", type=int, default=60)
    p.add_argument("--near", type=int, default=40)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--work", default="run/search_larger", help="folder for the compiled bridge")
    args = p.parse_args(argv)
    out = Path(args.out)
    (out / "searches").mkdir(parents=True, exist_ok=True)
    engine = Engine(args.pw, args.pseudo, out / "energies.csv")
    exe = learn.build(args.work) if "learn" in args.methods else None
    tasks = [
        (hosts, pairs, pressure, method)
        for pressure in PRESSURES
        for hosts, pairs in cases()
        for method in args.methods
        if not args.only or label(hosts, pairs, pressure) in args.only
    ]
    start, failed = time.time(), 0
    with ThreadPoolExecutor(args.jobs) as pool:
        futures = {
            pool.submit(search, engine, exe, *t, args.wide, args.near, out): t for t in tasks
        }
        for future in as_completed(futures):
            try:
                r = future.result()
            except Exception as error:  # the other searches are independent
                failed += 1
                print("failed", *futures[future], repr(error), flush=True)
                continue
            print(
                f"{time.time() - start:6.0f} s  {r['case']} {r['method']} H={r['enthalpy_ev']:.3f} "
                f"calculated={r['calculated']}",
                flush=True,
            )
    (out / "learn.json").write_text(json.dumps(learn.digests(), indent=1) + "\n")
    print(engine.solved, "new calculations", flush=True)
    return failed


if __name__ == "__main__":
    raise SystemExit(main())
