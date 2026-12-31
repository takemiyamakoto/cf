"""Let Makoto Learn find the cheapest structure around a D pair of fixed spacing."""

from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from . import learn
from .cells import EV_A3_GPA, Engine, Point, allowed, best_known, read_energies

HOSTS = ("Pd", "Ti", "Zr", "Y")
# Integer axes: (lowest value, step, number of steps).
RATIO = (0.70, 0.02, 80)
CENTRE = (0.0, 0.02, 25)
VOLUME = {
    "": (1.4, 0.1, 230),
    "Pd": (11.0, 0.2, 145),
    "Ti": (11.0, 0.2, 145),
    "Zr": (14.0, 0.2, 160),
    "Y": (16.0, 0.2, 170),
}
# Compressed or strongly flattened cells need more room.
WIDE_RATIO = (0.50, 0.02, 130)
WIDE_VOLUME = {
    "": (1.4, 0.1, 230),
    "Pd": (8.0, 0.2, 160),
    "Ti": (7.0, 0.2, 165),
    "Zr": (9.0, 0.2, 185),
    "Y": (9.0, 0.2, 255),
}
CAP = 60_000  # cost in meV given to rejected cells and to anything worse
SHIFT = 30_000


def axes(host, wide=False):
    shape = (WIDE_VOLUME[host], WIDE_RATIO) if wide else (VOLUME[host], RATIO)
    return (*shape, *([CENTRE] * 3 if host else []))


def around(p: Point):
    """A small box with finer steps, centred on a known structure."""
    volume = (max(1.0, p.volume - 2), 0.1, 40)
    ratio = (max(0.4, p.ratio - 0.3), 0.02, 30)
    centre = [(v - 0.12, 0.01, 24) for v in (p.x, p.y, p.z)] if p.host else []
    return (volume, ratio, *centre)


def point(host, spacing, integers, box=None) -> Point:
    box = box or axes(host)
    return Point(
        host, spacing, *(round(lo + step * n, 6) for (lo, step, _), n in zip(box, integers))
    )


def at_limit(box, integers):
    """Names of volume and shape if the best cell sits on their limits.

    The limits of the pair position are symmetry planes and mean nothing special.
    """
    return [n for n, (*_, top), k in zip(("volume", "ratio"), box, integers) if k in (0, top)]


def search(engine, exe, host, spacing, pressure, budget, zero, box):
    """Return the best structure and the running minimum after each call.

    The cost is the enthalpy per cell in meV above `zero`, plus a constant that keeps it
    positive. Rejected cells cost CAP, so the minimizer learns to avoid them.
    """
    trace = []

    def cost(integers):
        p = point(host, spacing, integers, box)
        value = CAP
        if allowed(p):
            try:
                energy = engine.energy(p.atoms(), label=f"{host}D2 s={spacing}")
                h = energy + pressure * EV_A3_GPA * p.volume
                value = min(CAP, max(0, round(1000 * (h - zero)) + SHIFT))
            except RuntimeError:
                pass
        trace.append(value)
        return value

    best, where = learn.minimize(exe, [n for *_, n in box], budget, cost)
    if best >= CAP:
        raise RuntimeError("no valid structure found")
    return {
        "host": host,
        "spacing_a": spacing,
        "pressure_gpa": pressure,
        "budget": budget,
        "rejected": sum(v == CAP for v in trace),
        "enthalpy_ev": (best - SHIFT) / 1000 + zero,
        "box": box,
        "at_limit": at_limit(box, where),
        "point": point(host, spacing, where, box).__dict__,
        "best_after": [min(trace[: n + 1]) - SHIFT for n in range(len(trace))],
    }


def settle(engine, exe, out, work, host, spacing, pressure, budget, zero, rounds, tolerance):
    """Zoom around the best known cell until a round gains less than `tolerance` eV.

    Every round is saved with the enthalpy it started from. The start is also kept in the
    work folder, so an interrupted round resumes in the same box with the same gain to beat.
    """
    stem = f"{host or 'D'}_{spacing:.2f}A_{pressure:.0f}GPa_zoom"
    history = []
    for _ in range(rounds):
        number = len(list((out / "searches").glob(f"{stem}*.json"))) + 1
        memo = Path(work) / f"{stem}{number}.start.json"
        if memo.exists():
            start = json.loads(memo.read_text())
        else:
            known = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
            before, p, _ = best_known(known, host, spacing, pressure)
            start = {"started_from_ev": before, "box": around(p)}
            memo.write_text(json.dumps(start) + "\n")
        r = search(engine, exe, host, spacing, pressure, budget, zero, start["box"])
        gain = max(0.0, start["started_from_ev"] - r["enthalpy_ev"])
        r |= {"round": number, "started_from_ev": start["started_from_ev"], "gain_ev": gain}
        (out / "searches" / f"{stem}{number}.json").write_text(json.dumps(r, indent=1) + "\n")
        history.append(r)
        print(
            f"round {number} {host or 'D':2} P={pressure:.0f} gain={gain:.3f} eV "
            f"H={r['enthalpy_ev']:.3f} at_limit={r['at_limit']} {r['point']}",
            flush=True,
        )
        if gain < tolerance:
            break
    return history


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pw", required=True, help="pw.x executable")
    p.add_argument("--pseudo", required=True, help="folder with the pinned pseudopotentials")
    p.add_argument("--out", default="results/structure_search")
    p.add_argument("--hosts", nargs="+", default=list(HOSTS), help='metals, or "none"')
    p.add_argument("--spacings", nargs="+", type=float, default=[0.35, 0.75])
    p.add_argument("--pressures", nargs="+", type=float, default=[0.0])
    p.add_argument("--budget", type=int, default=40)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument(
        "--box",
        choices=("standard", "wide", "zoom"),
        default="standard",
        help="wide has more room; zoom looks around the best structure calculated so far",
    )
    p.add_argument("--rounds", type=int, help="with zoom, repeat until a round gains little")
    p.add_argument("--settled", type=float, default=0.05, help="gain in eV that ends the rounds")
    p.add_argument("--work", default="run/search", help="folder for the compiled bridge")
    args = p.parse_args(argv)
    if args.rounds and args.box != "zoom":
        p.error("--rounds needs --box zoom")
    out = Path(args.out)
    (out / "searches").mkdir(parents=True, exist_ok=True)
    engine = Engine(args.pw, args.pseudo, out / "energies.csv")
    exe = learn.build(args.work)
    known = read_energies(out / "energies.csv", out / "checks" / "random_energies.csv")
    hosts = ["" if h == "none" else h for h in args.hosts]
    start = time.time()

    def job(task):
        host, spacing, pressure = task
        lo, step, n = VOLUME[host]
        middle = Point(host, 0.75, lo + step * (n // 2), 1.4, 0.5, 0.0, 0.24)
        # Include the pressure term, or compressed cells would all reach the cap.
        zero = engine.energy(middle.atoms(), label="zero")
        zero += pressure * EV_A3_GPA * middle.volume
        if args.rounds:
            return settle(
                engine, exe, out, args.work, *task, args.budget, zero, args.rounds, args.settled
            )[-1]
        box = axes(host, args.box == "wide")
        if args.box == "zoom":
            box = around(best_known(known, host, spacing, pressure)[1])
        r = search(engine, exe, host, spacing, pressure, args.budget, zero, box)
        name = f"{host or 'D'}_{spacing:.2f}A_{pressure:.0f}GPa_{args.box}.json"
        (out / "searches" / name).write_text(json.dumps(r, indent=1) + "\n")
        return r

    tasks = [(h, s, g) for g in args.pressures for s in args.spacings for h in hosts]
    failed = 0
    with ThreadPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(job, t): t for t in tasks}
        for future in as_completed(futures):
            try:
                r = future.result()
            except Exception as error:  # the other searches are independent
                failed += 1
                print("failed", *futures[future], repr(error), flush=True)
                continue
            print(
                f"{time.time() - start:6.0f} s  {r['host'] or 'D':2} s={r['spacing_a']:.2f} "
                f"P={r['pressure_gpa']:.0f} H={r['enthalpy_ev']:.3f} "
                f"rejected={r['rejected']} at_limit={r['at_limit']} {r['point']}",
                flush=True,
            )
    (out / "learn.json").write_text(json.dumps(learn.digests(), indent=1) + "\n")
    print(engine.solved, "new calculations", flush=True)
    return failed


if __name__ == "__main__":
    raise SystemExit(main())
