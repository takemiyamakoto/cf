"""Build, screen and archive the enlarged microscopic channel calculation."""

import argparse
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import (
    cluster_ladder,
    coupled,
    coupled_study,
    free_join,
    paired_basis,
    paired_checks,
    paired_match,
    paired_reduction,
    paired_witness,
    shifted,
    study,
    surface_transport,
)
from . import four_body as fb

GRIDS = range(3, 10)
RADII = range(22, 41)
SPINS = (0, 2)


@dataclass(frozen=True)
class Trial:
    grid: int = 9
    closed: int = 9
    split_fm: int = 26
    entrance: int = 15
    products: int = 15
    product_start: int | None = None

    def rank(self, j):
        nd = 14 + 2 * min(self.grid, 6)
        nt = 100 + 4 * self.grid
        return (
            self.entrance
            + (2 + j) * (self.products + paired_basis.COMPACT)
            + self.closed * (nd * (nd + 1) // 2 - 1 + (2 + j) * (nt - 1))
        )


def schedule():
    names = {Trial(): "primary"}
    sequence = []

    def scan(tag, entries):
        for size, trial in entries:
            if trial not in names:
                names[trial] = (
                    f"k{trial.grid}_c{trial.closed}_r{trial.split_fm}_d{trial.entrance}_p{trial.products}"
                )
                if trial.product_start is not None:
                    names[trial] += f"_exit{trial.product_start}"
            sequence.append(dict(series=tag, case=names[trial], size=size))

    for s, n, suffix in ((26, 15, ""), (32, 16, "_extended")):
        for kind, levels in (("intrinsic", range(3, 7)), ("trimer", range(6, 10))):
            scan(kind + suffix, [(k, Trial(k, 9, s, n, n)) for k in levels])
    scan("join", [(s, Trial(split_fm=s)) for s in range(26, 31)])
    for n, last in ((16, 31), (17, 31), (18, 33)):
        scan(f"join_16_{n}", [(s, Trial(9, 9, s, 16, n)) for s in range(last, 37)])
    scan("products", [(p, Trial(9, 9, 33, 16, p)) for p in range(15, 19)])
    scan("closed", [(i, Trial(closed=i)) for i in range(6, 10)])
    # Move one join while leaving the other fixed. Share diagonal solutions.
    for d, p, first, last, entry, exit_start, end in (
        (15, 15, 26, 30, 26, 26, 30),
        (16, 16, 31, 36, 32, 26, 32),
        (16, 17, 31, 36, 32, 29, 33),
    ):

        def separate(a, b):
            return Trial(9, 9, a, d, p, None if a == b else b)

        scan(f"entrance_{d}_{p}", [(a, separate(a, exit_start)) for a in range(first, last + 1)])
        scan(f"exit_{d}_{p}", [(b, separate(entry, b)) for b in range(exit_start, end + 1)])
    return {v: k for k, v in names.items()}, sequence


def spectra(out, levels):
    rows = []
    for k, ((_, states, spec), low) in sorted(levels.items()):
        for state, q, x, y in zip(("d", "t", "he3"), states, spec, low, strict=True):
            for i, (e, de) in enumerate(zip(x.energies, y[0], strict=True)):
                rows.append(
                    dict(
                        grid=k,
                        cluster=state,
                        rank=q.rank,
                        index=i,
                        energy_mev=e,
                        low_mev=de,
                        rounded_metric_error=x.norm_error,
                        rounded_residual_mev=x.residual_mev,
                    )
                )
    study.save_csv(out / "spectra.csv", rows)


def screen(u):
    """Expose admissible and rejected joins including longer open widths."""
    rows = []
    for split in RADII:
        data = paired_match.cut(u, split)
        for d in range(15, 19):
            for p in range(15, 19):
                sub = paired_match.select(u.j, data, range(d), range(p))
                checks = paired_match.check(sub[0])
                rows.append(
                    dict(
                        J=u.j,
                        split_fm=split,
                        entrance=d,
                        products=p,
                        accepted=not (checks["norm_failure"] or checks["energy_failure"]),
                        **checks,
                    )
                )
    return rows


def response(u, trial, *, cut=paired_match.cut):
    if (
        u.dimension - (3 + u.j) * 18
        != trial.rank(u.j) - trial.entrance - (2 + u.j) * trial.products
    ):
        raise ValueError("inconsistent basis dimensions")
    split = trial.split_fm
    data = cut(u, split, product_start=trial.product_start)
    sub = paired_match.select(u.j, data, range(trial.entrance), range(trial.products))
    r, diag = paired_match.solve(u.j, split, sub)
    if r is None:
        raise ArithmeticError(f"inadmissible join J={u.j} {trial}: {diag}")
    moved = surface_transport.relocate(r, product_start=trial.product_start)
    grid = np.linspace(0, shifted.LIMIT, 41)
    short = replace(moved, coefficients=moved.coefficients[:-2])
    flux = moved.react(grid)[1]
    err = np.max(abs(short.react(grid)[1] / flux - 1))
    if not (err < 1e-7 and np.all(flux > 0)):
        raise ArithmeticError("unreliable current expansion")
    # An intermediate with different entry and exit radii cannot be used
    # for a common-radius scattering boundary before transport.
    return r if trial.product_start is None else None, moved, dict(**diag, moment_flux_change=err)


def inventory(out, reductions, *, plan=None, evaluate=response):
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    cases, sequence = schedule() if plan is None else plan
    if {path.stem for path in out.glob("*.npz")} - cases.keys():
        raise ValueError("use a separate directory for this response set")
    rates, diagnostics, checks, external = [], [], [], []
    for name, trial in cases.items():
        row = dict(case=name, **asdict(trial), compact=paired_basis.COMPACT)
        row["product_start"] = trial.product_start or trial.split_fm
        pair = []
        partial = []
        print(name, flush=True)
        for j in SPINS:
            u = reductions[j, trial.grid, trial.closed]
            r, moved, diag = evaluate(u, trial)
            if name == "primary":
                checks.extend(surface_transport.relocation_check(r, moved))
                for e in (0.0, shifted.ENERGY, shifted.LIMIT):
                    external.extend(surface_transport.check(moved, e))
            diagnostics.append(dict(case=name, J=j, **diag))
            a, v = fb.threshold(moved)
            row[f"j{j}_rank"] = trial.rank(j)
            row[f"j{j}_real_a_fm"] = a.real
            row[f"j{j}_imag_a_fm"] = a.imag
            partial.extend((2 * j + 1) * v)
            pair.append(moved)
        row.update(qp_mev=pair[0].release[0], qn_mev=pair[0].release[1])
        row.update({k + "_kev_b": v for k, v in zip(coupled_study.LABELS, partial, strict=True)})
        row.update(sp_kev_b=sum(partial[::2]), sn_kev_b=sum(partial[1::2]))
        rates.append(row)
        coupled.save(out / (name + ".npz"), pair)
    refine = [
        dict(J=j, grid=k, closed=c, dimension=u.dimension, **diag)
        for (j, k, c), u in sorted(reductions.items())
        for diag in u.checks
    ]
    for filename, rows in (
        ("sequence", sequence),
        ("convergence", rates),
        ("diagnostics", diagnostics),
        ("refinement", refine),
        ("relocation", checks),
        ("exterior", external),
    ):
        study.save_csv(out / (filename + ".csv"), rows)


def assemble(out, scratch, jobs, *, cut=paired_match.cut):
    """Condense the microscopic basis and cross-check a chosen radial treatment."""
    out.mkdir(parents=True, exist_ok=True)
    levels = {k: cluster_ladder.extended(k, jobs) for k in GRIDS}
    spectra(out, levels)
    reductions = {}
    endpoints = []
    for j in SPINS:
        store = paired_basis.generate(j, levels[9][0][0], jobs, scratch)
        cache = {}
        for k in reversed(GRIDS):
            level, low = levels[k]
            matrix, _ = paired_basis.assemble(
                j, level, low, store, jobs, cache=cache if k >= 6 else None
            )
            if k == 9 and j == 2:
                row, _ = paired_witness.inspect(matrix, jobs=jobs)
                study.save_csv(out / "witness.csv", [row])
            for c in range(9, 5, -1) if k == 9 else [9]:
                reductions[j, k, c] = paired_reduction.eliminate(
                    j, level, low, matrix, c, 448, jobs
                )
            if k == 9:
                endpoints.extend(
                    paired_checks.endpoints(reductions[j, k, 9], matrix, jobs, cut=cut)
                )
            del matrix
        del store, cache
    study.save_csv(out / "endpoints.csv", endpoints)
    return reductions


def build(out, scratch, jobs):
    reductions = assemble(out, scratch, jobs)
    study.save_csv(out / "screen.csv", [r for j in SPINS for r in screen(reductions[j, 9, 9])])
    inventory(out, reductions)
    pair = coupled.load(out / "primary.npz")
    study.save_csv(out / "free_join.csv", free_join.scan(pair[0].release, radii=RADII))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/paired/expanded/scattering"))
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    if args.jobs < 1 or args.out.resolve() == args.scratch.resolve():
        parser.error("positive worker count and separate integral folder required")
    with threadpool_limits(limits=1):
        build(args.out, args.scratch, args.jobs)


if __name__ == "__main__":
    main()
