"""Screen finite-rank two-sided restrictions and generate coupled responses."""

import argparse
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path

from threadpoolctl import threadpool_limits

from . import four_body as fb
from . import (
    paired_match,
    paired_study,
    restricted_benchmark,
    restricted_match,
    restricted_overlap,
    restricted_witness,
    study,
)


@dataclass(frozen=True)
class Trial(paired_study.Trial):
    tail_rank: int = 2


def schedule():
    main = Trial(9, 9, 32, 16, 16)
    names = {main: "primary"}
    sequence = []

    def scan(tag, entries):
        for size, trial in entries:
            if trial not in names:
                names[trial] = (
                    f"k{trial.grid}_c{trial.closed}_r{trial.split_fm}_d{trial.entrance}"
                    f"_p{trial.products}_t{trial.tail_rank}"
                )
                if trial.product_start is not None:
                    names[trial] += f"_exit{trial.product_start}"
            sequence.append(dict(series=tag, case=names[trial], size=size))

    for ref, suffix in ((main, ""), (Trial(), "_short")):
        for kind, levels in (("intrinsic", range(3, 7)), ("trimer", range(6, 10))):
            scan(kind + suffix, [(k, replace(ref, grid=k)) for k in levels])
        scan("projection" + suffix, [(t, replace(ref, tail_rank=t)) for t in range(4)])
    scan("closed", [(c, replace(main, closed=c)) for c in range(6, 10)])
    scan("join_15", [(s, Trial(split_fm=s)) for s in range(25, 31)])
    for rank, first in ((0, 31), (1, 31), (2, 28), (3, 29)):
        scan(
            f"join_16_t{rank}",
            [(s, replace(main, split_fm=s, tail_rank=rank)) for s in range(first, 37)],
        )
    scan("projection_long", [(t, replace(main, split_fm=36, tail_rank=t)) for t in range(5)])
    scan("open", [(n, Trial(9, 9, 36, n, n)) for n in range(15, 18)])
    for key in ("entrance", "exit"):

        def separate(s):
            a, b = (s, 32) if key == "entrance" else (32, s)
            return replace(main, split_fm=a, product_start=b if a != b else None)

        scan(key, [(s, separate(s)) for s in range(28, 37)])
    return {v: k for k, v in names.items()}, sequence


def response(u, trial):
    cut = partial(restricted_match.apply, rank=trial.tail_rank)
    return paired_study.response(u, trial, cut=cut)


def inventory(out, reductions):
    paired_study.inventory(out, reductions, plan=schedule(), evaluate=response)


def screen(u):
    """Record each pivot check, including failures, before choosing any drive."""
    delta = restricted_match.residuals(u)
    rows = []
    for split in range(24, 37):
        for rank in restricted_benchmark.RANKS:
            data = restricted_match.apply(u, split, rank, delta=delta)
            for d in range(15, 19):
                for p in range(15, 19):
                    selected = paired_match.select(u.j, data, range(d), range(p))
                    th = ""
                    if d == p and d <= 17:
                        r, diag = paired_match.solve(u.j, split, selected)
                        diag.pop("asymmetry", None)
                        if r is not None:
                            th = fb.threshold(r)[1].sum() * (2 * u.j + 1)
                    else:
                        diag = paired_match.check(selected[0])
                    rows.append(
                        dict(
                            J=u.j,
                            split_fm=split,
                            rank=rank,
                            entrance=d,
                            products=p,
                            **diag,
                            weighted_threshold_kev_b=th,
                        )
                    )
    return rows


def analyze(out, reductions):
    """Repeat the independent scalar benchmarks, positivity scan and crystal inputs."""
    out.mkdir(parents=True, exist_ok=True)
    probes = list(restricted_overlap.examples())
    study.save_csv(out / "restricted.csv", probes)
    study.save_csv(out / "projection.csv", restricted_benchmark.compare(probes))
    study.save_csv(
        out / "screen.csv", [r for j in paired_study.SPINS for r in screen(reductions[j, 9, 9])]
    )
    study.save_csv(out / "energy_witness.csv", restricted_witness.diagnostics(reductions))
    study.save_csv(out / "taper.csv", restricted_witness.taper_scan(reductions))
    inventory(out, reductions)


def main(argv=None):
    from . import restricted_archive

    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--source", type=Path, help="directory of saved uncut reductions")
    group.add_argument(
        "--scratch", type=Path, help="generate integrals and eliminate internal states here"
    )
    parser.add_argument("--out", required=True, type=Path, help="new scattering directory")
    parser.add_argument(
        "--save-reduced", type=Path, help="save the uncut reductions from a full rebuild"
    )
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    if args.jobs < 1 or (args.save_reduced and args.source):
        parser.error("positive worker count required and --save-reduced requires --scratch")
    if args.out.exists() and any(args.out.iterdir()):
        parser.error("use an empty scattering directory")
    dirs = [p.resolve() for p in (args.out, args.scratch, args.source, args.save_reduced) if p]
    if len(dirs) != len(set(dirs)):
        parser.error("use separate input, output and scratch directories")
    with threadpool_limits(limits=1):
        if args.source:
            reductions = restricted_archive.load(args.source)
        else:
            cut = partial(restricted_match.apply, rank=Trial().tail_rank)
            reductions = paired_study.assemble(args.out, args.scratch, args.jobs, cut=cut)
            if args.save_reduced:
                restricted_archive.save(args.save_reduced, reductions)
        analyze(args.out, reductions)


if __name__ == "__main__":
    main()
