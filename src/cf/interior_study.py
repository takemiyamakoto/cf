"""Assemble directly restricted integrals and vary independent nuclear basis sizes."""

import argparse
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import (
    coupled,
    coupled_study,
    interior_basis,
    interior_integrals,
    paired_basis,
    paired_match,
    shifted,
    study,
    surface_transport,
)
from . import four_body as fb

SPINS = (0, 2)
# Keep the long and short radial scales throughout the nested open scan.
# Fill three gaps in the first 16 widths before appending two long lengths.
ORDER = tuple(i for i in range(16) if i not in (1, 4, 9)) + (4, 9, 1, 16, 17)
# For the 33 fm joint check, hold all three outer lengths and fill the
# interior gaps. The original scans already test adding the long tails.
JOINT_ORDER = tuple(i for i in range(18) if i not in (1, 4, 9)) + (4, 9, 1)
CLOSED = (0, 2, 4, 6, 8, 5, 3, 7, 1, 9, 10, 11, 12, 13, 14)


@dataclass(frozen=True)
class Case:
    nd: int = 6
    pairs: int = 9
    radius: int = 26
    nodes: int = 32
    opened: int = 16
    closed: int = 6
    compact: int = 128
    grid: str = "large"

    @property
    def group(self):
        return self.grid, self.radius, self.nodes

    @property
    def size(self):
        return {
            "large": (6, 3, 128),
            "small": (4, 2, 48),
            "extended": (7, 4, 128),
            "wide": (10, 3, 128),
            "joint": (10, 4, 128),
        }[self.grid]

    @property
    def radial_count(self):
        return 16 if self.grid in ("extended", "wide") else 18

    @property
    def open_ids(self):
        order = JOINT_ORDER if self.grid == "joint" else ORDER
        return sorted(order[: self.opened])

    @property
    def name(self):
        if self == Case():
            return "primary"
        return (
            f"{self.grid}_d{self.nd}_t{self.pairs}_s{self.radius}_q{self.nodes}"
            f"_o{self.opened}_c{self.closed}_b{self.compact}"
        )


def schedule():
    cases = {}
    seq = []

    def vary(tag, ref, key, values):
        for size in values:
            t = replace(ref, **{key: size})
            cases[t.name] = t
            seq.append(dict(series=tag, case=t.name, size=size))

    ref = Case()
    light = Case(4, 4, 26, 40, 16, 6, 48, "small")
    vary("open", ref, "opened", range(13, 19))
    vary("compact", ref, "compact", (32, 64, 96, 128))
    vary("closed", ref, "closed", range(3, 11))
    vary("deuteron", ref, "nd", range(3, 7))
    vary("trimers", ref, "pairs", range(4, 10))
    for n, suffix in ((16, ""), (17, "_17")):
        vary("join" + suffix, replace(ref, opened=n), "radius", range(26, 34))
        vary("join" + suffix + "_small", replace(light, opened=n), "radius", range(23, 31))
    vary("join_18", replace(ref, opened=18), "radius", range(26, 34))
    vary("coulomb", light, "nodes", (16, 24, 32, 40))
    vary("open_small", light, "opened", range(13, 19))
    vary("closed_small", light, "closed", range(3, 15))
    extended = Case(nd=7, pairs=16, grid="extended")
    vary("deuteron_extended", extended, "nd", range(4, 8))
    vary("trimers_extended", extended, "pairs", range(13, 17))
    vary("deuteron_wide", replace(ref, nd=10, grid="wide"), "nd", range(7, 11))
    joint = Case(nd=10, pairs=16, opened=18, radius=33, grid="joint")
    vary("join_joint", joint, "radius", range(30, 34))
    vary("deuteron_joint", joint, "nd", range(7, 11))
    vary("trimers_joint", joint, "pairs", range(13, 17))
    vary("open_joint", joint, "opened", range(15, 19))
    vary("compact_joint", joint, "compact", (32, 64, 96, 128))
    vary("closed_joint", joint, "closed", range(6, 10))
    return cases, seq


def primitive(j, case, jobs):
    d, t, m = case.size
    b = interior_basis.make(
        j, paired_basis.widths()[: case.radial_count], nd=d, nt=t, compact=m, jobs=jobs
    )
    y = interior_integrals.elements(b.rows, j, b.fit, case.radius, jobs=jobs, nq=case.nodes)
    return b, y


def contracted(b, y, trial, jobs):
    if (trial.nd, trial.pairs) == (trial.size[0], trial.size[1] ** 2):
        small, n, h = b, *y
    else:
        small, n, h = interior_basis.subset(b, *y, nd=trial.nd, pairs=trial.pairs, jobs=jobs)
    return interior_basis.contract(
        small, n, h, trial.radius, jobs=jobs, closed_ids=sorted(CLOSED[: trial.closed])
    )


def screen(a, case):
    """Check the D-D principal block independently of all other selected coordinates."""
    b = a.basis
    n, h, _ = interior_basis._select(a, len(b.widths), 0, 0)
    size = len(b.widths)
    energy = interior_basis._pencil(b, n, h, -35.0)
    stack = np.stack([np.stack([x[:size, :size] for x in q], axis=-1) for q in (n, energy)])
    for count in range(15, size + 1):
        diag = paired_match.check(stack[:, :count, :count])
        yield dict(
            J=b.j, grid=case.grid, radius=case.radius, nodes=case.nodes, opened=count, **diag
        )


def evaluate(a, case, jobs, *, orthogonal_open=False):
    r, diag = interior_basis.response(
        a,
        opened=case.open_ids,
        closed=sorted(CLOSED[: case.closed]),
        compact=case.compact,
        jobs=jobs,
        orthogonal_open=orthogonal_open,
    )
    if r is None:
        return None, diag
    moved = surface_transport.relocate(r)
    grid = np.linspace(0, shifted.LIMIT, 41)
    flux = moved.react(grid)[1]
    change = np.max(
        abs(replace(moved, coefficients=moved.coefficients[:-2]).react(grid)[1] / flux - 1)
    )
    if not (change < 1e-7 and np.all(flux > 0)):
        raise ArithmeticError("unreliable transported series")
    diag["transported_flux_change"] = float(change)
    return (r, moved), diag


def inventory(out, results, checks_by_group, *, design=None):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    cases, seq = schedule() if design is None else design
    if {p.stem for p in out.glob("*.npz")} - cases.keys():
        raise ValueError("unexpected solution in output directory")
    rates, checks, diagnostics, external = [], [], [], []
    for name, t in cases.items():
        row = dict(
            case=name,
            **asdict(t),
            open_indices=" ".join(map(str, t.open_ids)),
            closed_indices=" ".join(map(str, sorted(CLOSED[: t.closed]))),
        )
        pair = []
        waves = []
        for j in SPINS:
            result, diag = results[j, name]
            if result is None:
                raise ArithmeticError(f"rejected {name} J={j}: {diag}")
            r, moved = result
            diagnostics.append(dict(case=name, J=j, **diag))
            if name == "primary":
                checks.extend(surface_transport.relocation_check(r, moved))
                for energy in (0.0, shifted.ENERGY, shifted.LIMIT):
                    external.extend(surface_transport.check(moved, energy))
            pair.append(moved)
            a, v = fb.threshold(moved)
            row[f"j{j}_rank"] = diag["dimension"]
            row[f"j{j}_real_a_fm"] = a.real
            row[f"j{j}_imag_a_fm"] = a.imag
            waves.extend((2 * j + 1) * v)
        np.testing.assert_array_equal(pair[0].release, pair[1].release)
        row.update(qp_mev=pair[0].release[0], qn_mev=pair[0].release[1])
        row.update({k + "_kev_b": v for k, v in zip(coupled_study.LABELS, waves, strict=True)})
        row.update(sp_kev_b=sum(waves[::2]), sn_kev_b=sum(waves[1::2]))
        rates.append(row)
        coupled.save(out / (name + ".npz"), pair)
    for tag, data in [
        (
            "screen",
            sorted(
                checks_by_group,
                key=lambda r: tuple(r[k] for k in ("grid", "radius", "nodes", "J", "opened")),
            ),
        ),
        ("convergence", rates),
        ("sequence", seq),
        ("diagnostics", diagnostics),
        ("relocation", checks),
        ("exterior", external),
    ]:
        study.save_csv(out / (tag + ".csv"), data)


def build(out, jobs):
    cases, _ = schedule()
    results = {}
    margins = []
    for j in SPINS:
        for group in dict.fromkeys(t.group for t in cases.values()):
            trials = [t for t in cases.values() if t.group == group]
            print("integrals", j, group, flush=True)
            b, y = primitive(j, trials[0], jobs)
            for key in dict.fromkeys((t.nd, t.pairs) for t in trials):
                selection = [t for t in trials if (t.nd, t.pairs) == key]
                a = contracted(b, y, max(selection, key=lambda t: t.closed), jobs)
                if key == (trials[0].size[0], trials[0].size[1] ** 2):
                    margins.extend(screen(a, trials[0]))
                for t in selection:
                    print("solving", j, t.name, flush=True)
                    results[j, t.name] = evaluate(a, t, jobs)
                del a
            del y
    inventory(out, results, margins)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error("positive worker count required")
    with threadpool_limits(limits=1):
        build(args.out, args.jobs)


if __name__ == "__main__":
    main()
