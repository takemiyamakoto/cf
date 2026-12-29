"""Continue electronic refinement with a bounded local queue and full rate checks.

Real-space and plane-wave batches are sequential. Rerun with the same work
tree to resume an interrupted calculation. A finite mesh cap is a resource
limit only. Exit code 2 means a grid test is still incomplete or unstable.
"""

import argparse
import fcntl
import json
import math
import shutil
import signal
import time
from collections import defaultdict
from pathlib import Path

from . import (
    approach,
    inner_quadrature,
    refined_compare,
    refined_queue,
    refined_replay,
)


def next_level(summary, max_mesh):
    """Only continue paths which still fail a driven or thermal k-grid test."""
    pending = defaultdict(set)
    for row in summary:
        if row["axis"] != "outer" or row["status"] == "stable":
            continue
        mesh = int(row["current"]) + 2
        if mesh <= max_mesh:
            pending[mesh].add(row["path"])
    if pending:
        target = min(pending)
        return target, sorted(pending[target])
    return None


def _check(args):
    marker = args.root / "scan.json"
    marker.unlink(missing_ok=True)
    # surfaces() verifies every outer archive as part of replay.
    refined_replay.collect(args.work, args.root, verify_existing=False)
    report = refined_replay.replay(
        args.root, args.cache, min(2, args.jobs), verify=args.verify, incremental=args.pathwise
    )
    if args.pathwise and all(r["both_stable"] for r in report["coverage"]):
        # Repeat the rate reduction independently of the incremental table cache.
        report = refined_replay.replay(args.root, args.cache, 1, verify=True)
    refined_compare.report(args.root)
    leaders = refined_replay._read(args.root / "leaders.csv")
    best = max((r for r in leaders if r["selection"] == "latest"), key=lambda r: float(r["gain"]))
    tmp = marker.with_suffix(".tmp")
    tmp.write_text(json.dumps(dict(coverage=report["coverage"], best=best), indent=2) + "\n")
    tmp.replace(marker)
    for c in report["coverage"]:
        print(c["material"], c["inner_status"], c["outer_status"], flush=True)
    return report


def _path_order(work, names, mesh):
    """Finish the most advanced path first, independent of its reaction rate."""
    tasks = {t[0]: t for t in approach.paths()}

    def remaining(name):
        base = work / f"k{mesh}" / name
        return sum(
            not (base / f"{k:02d}" / "checkpoint.json").is_file()
            for k, _ in refined_replay.refined_pw.direct(tasks[name])
        )

    return sorted(names, key=lambda name: (remaining(name), name))


def _ready_inner(task, root):
    _, digest = inner_quadrature._source(task, refined_replay.BASE)
    return all(
        inner_quadrature._complete(
            root / "inner" / label / "periodic" / (task[0] + ".json"),
            task,
            inner_quadrature._metadata(label, digest),
        )
        for label in inner_quadrature.GRIDS
    )


def _ready(args):
    while not (args.work / "finish").exists():
        jobs = args.work / "jobs"
        if (not jobs.is_file() or int(jobs.read_text()) > 0) and not refined_queue._pressure():
            if shutil.disk_usage(args.work).free < args.disk_gib * 2**30:
                raise refined_queue.DiskReserve(args.disk_gib)
            return True
        time.sleep(3)
    return False


def run(args):
    """An interruption cannot turn a partially collected mesh into a pass."""
    if (
        args.jobs < 1
        or args.max_mesh < 4
        or args.max_mesh % 2
        or args.max_mesh > 80
        or not math.isfinite(args.memory_gib)
        or args.memory_gib < 6
        or not math.isfinite(args.disk_gib)
        or args.disk_gib < 0
    ):
        raise ValueError("invalid grid or resource limits")
    if not (args.root / "nuclear/scattering" / (refined_replay.LARGEST + ".npz")).is_file():
        raise ValueError("prepare the enlarged nuclear scattering archive before the scan")
    args.work.mkdir(parents=True, exist_ok=True)
    with (args.work / ".scan.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        # One at a time keeps the large, transient Becke partitions separate.
        for task in approach.paths():
            if not _ready(args):
                return False
            if _ready_inner(task, args.root):
                continue
            if args.pathwise:
                raise ValueError("pathwise outer scans require the completed inner grids")
            inner_quadrature._worker(
                task,
                refined_replay.BASE,
                args.integrals,
                args.root / "inner",
                tuple(inner_quadrature.GRIDS),
            )
        # A base-only path cannot pass three increases. Finish one of these
        # first on restart, without blocking on a replay of older meshes.
        initial = []
        if args.pathwise:
            refined_replay.collect(args.work, args.root, verify_existing=False)
            initial = [
                name
                for name, c, *_ in approach.paths()
                if c.name not in ("PdD", "PdD075")
                and not (args.root / "outer" / "k4" / name / "surface.json").exists()
            ]
        while _ready(args):
            if initial:
                step = (4, initial)
                initial = []
            else:
                results = _check(args)
                if all(r["both_stable"] for r in results["coverage"]):
                    return True
                step = next_level(results["paths"], args.max_mesh)
            if not step:
                break
            mesh, names = step
            if args.pathwise:
                names = _path_order(args.work, names, mesh)
            print("Refining", names[0] if args.pathwise else len(names), "on", mesh, flush=True)
            plan = refined_queue.plan(args.work, names=names, mesh=mesh)
            count = refined_queue.run(
                plan,
                pw=args.pw,
                pseudo=args.pseudo,
                nls=args.nls,
                nlf=args.nlf,
                cold=args.cold,
                jobs=args.jobs,
                memory_gib=args.memory_gib,
                disk_gib=args.disk_gib,
                one_path=args.pathwise,
            )
            if (args.work / "finish").exists():
                break
            if count == 0:
                raise RuntimeError("no new electronic calculation despite pending path")
    return False


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--integrals", type=Path)
    p.add_argument("--pw", default="pw.x")
    p.add_argument("--pseudo", required=True, type=Path)
    p.add_argument("--nls", type=Path)
    p.add_argument("--nlf", type=Path)
    p.add_argument("--cold", action="store_true")
    p.add_argument("--memory-gib", type=float, default=16)
    p.add_argument("--disk-gib", type=float, default=30)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--max-mesh", type=int, default=12)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--pathwise", action="store_true", help="check rates after every outer path")
    args = p.parse_args(argv)

    def terminate(*_):
        raise KeyboardInterrupt()

    signal.signal(signal.SIGTERM, terminate)
    try:
        complete = run(args)
    except refined_queue.HostPressure as exc:
        print(str(exc), flush=True)
        raise SystemExit(75) from exc
    except refined_queue.DiskReserve as exc:
        reserve = exc.args[0]
        print(f"Waiting for {reserve:.2f} GiB of scratch space", flush=True)
        if refined_queue._supervised():
            tmp = args.work / ".reserve.tmp"
            tmp.write_text(str(reserve))
            tmp.replace(args.work / ".reserve")
        raise SystemExit(75) from exc
    if not complete:
        print("Electronic convergence not established. See coverage.csv and paths.csv.")
        raise SystemExit(2)


if __name__ == "__main__":
    main()
