"""Continue electronic refinement with a bounded local queue and full rate checks.

Real-space and plane-wave batches are sequential. Rerun with the same work
tree to resume an interrupted calculation. A finite mesh cap is a resource
limit only. Exit code 2 means a grid test is still incomplete or unstable.
"""

import argparse
import fcntl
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
    refined_replay.collect(args.work, args.root)
    report = refined_replay.replay(args.root, args.cache, min(2, args.jobs), verify=args.verify)
    refined_compare.report(args.root)
    for c in report["coverage"]:
        print(c["material"], c["inner_status"], c["outer_status"], flush=True)
    return report


def _ready(args):
    while not (args.work / "finish").exists():
        jobs = args.work / "jobs"
        if (not jobs.is_file() or int(jobs.read_text()) > 0) and not refined_queue._pressure():
            if shutil.disk_usage(args.work).free < args.disk_gib * 2**30:
                raise OSError("insufficient free disk space")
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
            inner_quadrature._worker(
                task,
                refined_replay.BASE,
                args.integrals,
                args.root / "inner",
                tuple(inner_quadrature.GRIDS),
            )
        while _ready(args):
            results = _check(args)
            if all(r["both_stable"] for r in results["coverage"]):
                return True
            step = next_level(results["paths"], args.max_mesh)
            if not step:
                break
            mesh, names = step
            print("Refining", len(names), "paths on", mesh, flush=True)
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
    args = p.parse_args(argv)

    def terminate(*_):
        raise KeyboardInterrupt()

    signal.signal(signal.SIGTERM, terminate)
    if not run(args):
        print("Electronic convergence not established. See coverage.csv and paths.csv.")
        raise SystemExit(2)


if __name__ == "__main__":
    main()
