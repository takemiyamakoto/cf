"""Enlarge the direct interior calculation and check every reaction channel."""

import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import (
    coupled,
    interior_basis,
    interior_integrals,
    paired_basis,
    radial_accuracy,
    study,
    surface_transport,
)
from . import interior_study as direct
from .tail_accuracy import PRODUCTION_ENDPOINTS

RADII = (40, 41, 42, 43, 44)
OUTER = (14.1, 16.6, 20.0, 27.0, 42.0)
# Hold long lengths fixed while filling the same three short/intermediate
# gaps as in the previous joint test.
OPEN_ORDER = tuple(i for i in range(20) if i not in (1, 4, 9)) + (4, 9, 1)


def widths():
    return np.r_[paired_basis.widths()[:15], 1 / np.square(OUTER)]


@dataclass(frozen=True)
class Case(direct.Case):
    nd: int = 12
    pairs: int = 16
    radius: int = 42
    nodes: int = 40
    opened: int = 20
    closed: int = 7
    compact: int = 192
    grid: str = "plateau"

    @property
    def size(self):
        return 12, 4, 192

    @property
    def radial_count(self):
        return len(OPEN_ORDER)

    @property
    def open_ids(self):
        return sorted(OPEN_ORDER[: self.opened])

    @property
    def name(self):
        return "primary" if self == Case() else super().name


def schedule():
    cases = {}
    seq = []
    for tag, key, sizes in (
        ("join", "radius", RADII),
        ("deuteron", "nd", range(9, 13)),
        ("trimers", "pairs", range(13, 17)),
        ("open", "opened", range(17, 21)),
        ("compact", "compact", (96, 128, 160, 192)),
        ("closed", "closed", range(6, 10)),
    ):
        for size in sizes:
            trial = replace(Case(), **{key: size})
            cases[trial.name] = trial
            seq.append(dict(series=tag, case=trial.name, size=size))
    # A simultaneous expansion tests cancellations or amplification between
    # axes. Its last level already occurs in the closed-width scan.
    for i in range(4):
        trial = Case(nd=9 + i, pairs=13 + i, opened=17 + i, compact=96 + 32 * i, closed=6 + i)
        cases[trial.name] = trial
        seq.append(dict(series="combined", case=trial.name, size=i + 1))
    return cases, seq


def basis(j, jobs=1):
    d, t, m = Case().size
    lengths = np.geomspace(*PRODUCTION_ENDPOINTS, d)
    return interior_basis.make(j, widths(), nd=d, nt=t, compact=m, jobs=jobs, d_lengths=lengths)


def primitive(b, radius, jobs):
    return interior_integrals.elements(b.rows, b.j, b.fit, radius, jobs=jobs, nq=Case().nodes)


def solve_group(b, y, trials, jobs):
    """Reuse a rotation for changes in open, closed and compact size."""
    largest = max(trials, key=lambda t: t.closed)
    if any((t.group, t.nd, t.pairs) != (largest.group, largest.nd, largest.pairs) for t in trials):
        raise ValueError("need a shared domain and shared internal grids")
    a = direct.contracted(b, y, largest, jobs)
    controls = []
    if (largest.nd, largest.pairs) == (Case().nd, Case().pairs):
        controls = list(direct.screen(a, largest))
    answers = {}
    for t in trials:
        pair, info = direct.evaluate(a, t, jobs, orthogonal_open=True)
        if pair is None:
            raise ArithmeticError(f"rejected J={b.j} {t.name}: {info}")
        answers[b.j, t.name] = pair, info
    return answers, controls


def save_native(out, results):
    """Retain the unpropagated solution for each matching surface."""
    native = Path(out) / "native"
    native.mkdir(exist_ok=True, parents=True)
    for radius in RADII:
        name = Case(radius=radius).name
        pair = [results[j, name][0][0] for j in direct.SPINS]
        if any(r.radius != radius for r in pair):
            raise ValueError("native matching radius mismatch")
        coupled.save(native / f"r{radius}.npz", pair)


def inventory(out, results, controls):
    out = Path(out)
    cases, seq = schedule()
    if set(results) != {(j, name) for j in direct.SPINS for name in cases}:
        raise ValueError("incomplete spin pair inventory")
    expected = {(j, r, k) for j in direct.SPINS for r in RADII for k in range(15, 21)}
    if (
        len(controls) != len(expected)
        or {(q["J"], q["radius"], q["opened"]) for q in controls} != expected
    ):
        raise ValueError("incomplete Gram checks")
    direct.inventory(out, results, controls, design=(cases, seq))
    save_native(out, results)
    # Check each inward transport independently against an on-shell solve.
    transport = []
    for radius in RADII:
        name = Case(radius=radius).name
        for j in direct.SPINS:
            pair, _ = results[j, name]
            for row in surface_transport.relocation_check(*pair):
                if not row["max_current_change"] < 1.0e-9:
                    raise ArithmeticError("inconsistent surface transport")
                transport.append(dict(case=name, **row))
    study.save_csv(out / "transport.csv", transport)


def build(out, jobs=1):
    if jobs < 1:
        raise ValueError("expected positive worker count")
    cases, _ = schedule()
    results, controls = {}, []
    with threadpool_limits(limits=1):
        for j in direct.SPINS:
            b = basis(j, jobs)
            for radius in RADII:
                print("integrating", j, radius, flush=True)
                y = primitive(b, radius, jobs)
                trials = [t for t in cases.values() if t.radius == radius]
                for nd, pairs in dict.fromkeys((t.nd, t.pairs) for t in trials):
                    group = [t for t in trials if t.nd == nd and t.pairs == pairs]
                    print("solving", j, radius, nd, pairs, flush=True)
                    answers, checks = solve_group(b, y, group, jobs)
                    results.update(answers)
                    controls.extend(checks)
                del y
    inventory(out, results, controls)


def radial_test(out):
    """Use the same release energies and test loads on both length grids."""
    release = basis(0).release
    rows = []
    for name, grid in (("previous", None), ("enlarged", 1 / np.sqrt(widths()))):
        records = radial_accuracy.scan(release, (32, 33, 36, 38, *RADII, 46), lengths=grid)
        rows.extend(dict(grid=name, **r) for r in records)
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    study.save_csv(out, rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--radial-only", action="store_true")
    args = parser.parse_args(argv)
    if not args.radial_only:
        build(args.out, args.jobs)
    radial_test(args.out / "radial.csv")


if __name__ == "__main__":
    main()
