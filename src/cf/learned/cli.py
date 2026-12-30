"""Command line for the learned search. See docs/learned.md."""

from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from ..study import save_csv, save_json
from . import check, report
from .makoto import PROBES, Kamotsu, LearnError, find_binary
from .proposers import ARCHITECTURES
from .score import version
from .search import METHODS, WIDTHS, run_method
from .space import NAMES, STEPS, Box, decode, encode, read_bounds
from .store import Store


def _parser():
    parser = argparse.ArgumentParser(prog="python -m cf.learned", description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    search = commands.add_parser("search", help="run or resume searches")
    search.add_argument("--methods", nargs="+", choices=[*METHODS, "all"], default=["learn"])
    search.add_argument("--seeds", nargs="+", type=int, default=[0], metavar="N")
    search.add_argument("--budget", type=int, default=96, help="cf evaluations per method and seed")
    search.add_argument("--initial", type=int, default=24, help="shared Sobol points per seed")
    search.add_argument("--bounds", help="JSON object or file, name: [low, high]")
    checks = commands.add_parser("check", help="held-out errors and finer numerics")
    checks.add_argument("--rows", nargs="+", type=int, default=[24, 48, 96], metavar="N")
    for command in (search, checks):
        command.add_argument("--kamotsu", help="learner binary (default: CF_KAMOTSU, then PATH)")
        command.add_argument("--timeout", type=float, default=120, help="seconds per learner call")
        command.add_argument("--architectures", nargs="+", default=list(ARCHITECTURES))
        command.add_argument("--jobs", type=int, default=1, help="worker processes")
    tables = commands.add_parser("report", help="write tables and the figure")
    tables.add_argument("--results", type=Path, default=Path("results/learned"))
    for command in (search, checks, tables):
        command.add_argument("--out", type=Path, default=Path("run/learned"), help="run directory")
    return parser


def _settings(args, box, digest):
    return {
        "score_version": version(),
        "bounds": {n: [a, b] for n, a, b in zip(NAMES, box.low, box.high, strict=True)},
        "grid_steps_per_unit": STEPS,
        "initial": args.initial,
        "box_widths": WIDTHS,
        "architectures": args.architectures,
        "probes": PROBES,
        "kamotsu_sha256": digest,
    }


def _agree(path, settings):
    """Refuse to resume a directory made with different settings."""
    settings = json.loads(json.dumps(settings))
    if path.exists():
        saved = json.loads(path.read_text("utf-8"))
        # The binary may be added later by a run that includes the learn method.
        for data in (saved, settings):
            if not data["kamotsu_sha256"]:
                data["kamotsu_sha256"] = saved["kamotsu_sha256"] or settings["kamotsu_sha256"]
        if changed := sorted(k for k in settings if saved.get(k) != settings[k]):
            raise ValueError(f"{path} has different {changed}. Use a new --out directory")
    save_json(path, settings)


def _search_seed(args, seed, box, binary, jobs):
    directory = args.out / f"seed-{seed}"
    directory.mkdir(parents=True, exist_ok=True)
    others = sorted(p for p in args.out.glob("**/scores.csv") if p.parent != directory)
    lines = []

    def show(point, result):
        value = f"{result.gain:9.3f}" if result.ok else result.status
        print(f"seed {seed}  scored {value}  in {result.seconds:.1f} s", flush=True)

    with Store(directory / "scores.csv", others=others, jobs=jobs, progress=show) as store:
        for method in args.methods:
            kamotsu = None
            if method == "learn":
                kamotsu = Kamotsu(binary, directory / "work", timeout=args.timeout)
            run = run_method(
                *(method, seed, args.budget, args.initial, box, store, directory),
                kamotsu=kamotsu,
                architectures=args.architectures,
            )
            gain, point = run.best()
            line = f"seed {seed}  {method:10}  {len(run.points)} evaluations  best "
            line += f"{gain:.3f} at {point}" if point else "none valid"
            print(line, flush=True)
            lines.append(line)
    return lines


def search(args):
    if "all" in args.methods:
        args.methods = list(METHODS)
    args.methods = [m for m in METHODS if m in args.methods]
    args.seeds = list(dict.fromkeys(args.seeds))
    if not 2 <= args.initial < args.budget or args.jobs < 1 or min(args.seeds) < 0:
        raise ValueError("need 2 <= initial < budget, at least one job and nonnegative seeds")
    if "evolution" in args.methods and args.initial < 5:
        raise ValueError("evolution needs at least five initial points")
    box = read_bounds(args.bounds)
    binary = digest = None
    if "learn" in args.methods:
        binary = find_binary(args.kamotsu)
        digest = Kamotsu(binary, args.out / "work").digest
    args.out.mkdir(parents=True, exist_ok=True)
    _agree(args.out / "settings.json", _settings(args, box, digest))
    # Several seeds run side by side. A single seed scores each batch in parallel.
    workers = min(args.jobs, len(args.seeds))
    if workers == 1:
        lines = [_search_seed(args, s, box, binary, args.jobs) for s in args.seeds]
    else:
        inner = args.jobs // workers
        with ProcessPoolExecutor(workers) as pool:
            tasks = [pool.submit(_search_seed, args, s, box, binary, inner) for s in args.seeds]
            lines = [t.result() for t in tasks]
    print("\nEvery value below is a cf calculation, in log10 of added energy per unit work.")
    print("\n".join(line for group in lines for line in group))


def _load_settings(directory):
    path = directory / "settings.json"
    if not path.exists():
        raise ValueError(f"{directory} has no finished search")
    settings = json.loads(path.read_text("utf-8"))
    low, high = zip(*(settings["bounds"][n] for n in NAMES), strict=True)
    return settings, Box(low, high)


def run_check(args):
    settings, box = _load_settings(args.out)
    runs = report.load(args.out)
    kamotsu = Kamotsu(find_binary(args.kamotsu), args.out / "work", timeout=args.timeout)
    if settings["kamotsu_sha256"] not in (None, kamotsu.digest):
        raise ValueError("this is a different learner binary from the one used in the search")
    folder = args.out / "heldout"
    folder.mkdir(exist_ok=True)
    others = [p for p in args.out.glob("seed-*/scores.csv")]
    with Store(folder / "scores.csv", others=others, jobs=args.jobs) as store:
        test = check.held_out_points(box)
        valid = [(p, s.gain) for p, s in zip(test, store(test), strict=True) if s.ok]
        test, truth = zip(*valid, strict=True)
        rows = []
        for seed in runs.get("sobol", {}):
            for n in args.rows:
                points = box.sobol(n, seed)
                pairs = [(p, s.gain) for p, s in zip(points, store(points), strict=True) if s.ok]
                results = check.accuracy(
                    *zip(*pairs, strict=True),
                    *(test, truth, box, kamotsu, args.architectures),
                )
                for r in results:
                    base = {"seed": seed, "training_rows": len(pairs), "requested_rows": n}
                    base |= {"test_rows": len(test), "model": "", "status": ""}
                    base |= dict.fromkeys(("mean_error", "max_error", "seconds"))
                    rows.append(base | r)
                    print(seed, n, r, flush=True)
        if rows:
            save_csv(args.out / "heldout.csv", rows)
        best = []
        for method, by_seed in runs.items():
            points = {encode(r) for s in by_seed.values() for r in s if r["status"] == "ok"}
            gain, point = max((store.scores[p].gain, p) for p in points)
            best.append(
                (gain, point, {"method": method} | check.refine(point, store.scores[point]))
            )
            print(best[-1][2], flush=True)
        save_csv(args.out / "best.csv", [row for *_, row in best])
        scan = check.scan(max(best, key=lambda b: b[:2])[1], box)
        rows = [
            {"varied": name}
            | decode(point)
            | {"status": s.status, "gain": s.gain, "gross_gain": s.gross_gain}
            for (name, point), s in zip(scan, store([p for _, p in scan]), strict=True)
        ]
        save_csv(args.out / "scan.csv", rows)


def run_report(args):
    settings, _ = _load_settings(args.out)
    for row in report.write(args.out, args.results, settings["initial"]):
        print({k: round(v, 3) if isinstance(v, float) else v for k, v in row.items()})


def main(argv=None):
    parser = _parser()
    args = parser.parse_args(argv)
    try:
        {"search": search, "check": run_check, "report": run_report}[args.command](args)
    except (LearnError, ValueError) as error:
        parser.exit(1, f"error: {error}\n")
