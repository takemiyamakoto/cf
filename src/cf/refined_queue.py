"""Resume a single-host queue of half-shifted Quantum ESPRESSO calculations.

Use a local POSIX filesystem supporting flock and symlinks. A work tree
contains k{mesh}/{path}/{index:02d}. Seed roots --nls and --nlf point
directly at the original 2³ and 4³ paths. With --cold, missing base
calculations can be regenerated under the work tree. Jobs never write
to external seed roots. Each invocation validates the full restart chain.

Set the work directory's jobs file to a smaller concurrency cap, or 0 to
pause launching. Running calculations can finish. A finish file drains
the queue and exits after current children have been validated. Remove it
before resuming. Each completed child has a checkpoint.json containing
the outgoing charge digest and the input and output file digests.
"""

import argparse
import fcntl
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from collections import defaultdict
from dataclasses import dataclass, replace
from pathlib import Path
from xml.etree.ElementTree import ParseError, fromstring

import numpy as np

from . import approach, qe, refined_pw, study

CHARGE = Path("cf.save/charge-density.hdf5")
SCHEMA = Path("cf.save/data-file-schema.xml")
POLL = 2.0


class HostPressure(RuntimeError):
    """The OS requested memory while a worker was running."""


class DiskReserve(OSError):
    """There is insufficient room for the solver's temporary files."""

    def __str__(self):
        return f"disk space below queue reserve of {self.args[0]:.2f} GiB"


def _supervised():
    # A single protected process group lets the watchdog stop the entire
    # scan, including a worker still in the middle of starting up.
    return os.environ.get("CF_SCAN_PARENT") == str(os.getppid()) and os.getpgrp() == os.getpid()


@dataclass(frozen=True)
class Point:
    task: tuple
    mesh: int
    index: int
    radius: float

    @property
    def base(self):
        return 4 if self.task[1].name in ("PdD", "PdD075") else 2

    @property
    def path(self):
        return Path(self.task[0]) / f"{self.index:02d}"

    def deck(self):
        _, c, _, pair, _ = self.task
        if self.mesh == self.base:
            atoms = approach.move(c, pair, self.radius)
            return qe.input_text(atoms, self.mesh, offset=1, forces=True)
        return refined_pw.input_text(c, pair, self.radius, self.mesh)


@dataclass(frozen=True)
class Plan:
    work: Path
    points: tuple
    tasks: dict


def plan(work, *, names=None, mesh=None):
    """Select final meshes. An explicit mesh skips paths already at that base."""
    if mesh is not None and (type(mesh) is not int or not 4 <= mesh <= 80 or mesh % 2):
        raise ValueError("expected an even mesh from 4 to 80")
    tasks = {t[0]: t for t in approach.paths()}
    names = list(tasks) if names is None else ([names] if isinstance(names, str) else list(names))
    if len(set(names)) != len(names) or set(names) - tasks.keys():
        raise ValueError("unknown or repeated path name")
    points = []
    for name in names:
        t = tasks[name]
        for k, r in refined_pw.direct(t):
            p = Point(t, mesh, k, r)
            if mesh is None or mesh > p.base:
                points.append(replace(p, mesh=mesh or p.base + 2))
    if not points:
        raise ValueError("no selected paths need that mesh")
    return Plan(Path(work).resolve(), tuple(points), tasks)


@dataclass(frozen=True)
class Job:
    point: Point
    folder: Path
    source: Path | None
    external: bool = False


def _stages(p, nls, nlf):
    """Deduplicate identical equilibrium decks before choosing their seeds.

    Existing 00 links can refer to another bond outside the requested names.
    Resolve the actual owner's task first. Even identical input decks can
    have distinct byte hashes for their independently written HDF5 files.
    """
    stages = defaultdict(dict)
    links = {}
    owners = {}

    def add(q):
        folder = p.work / f"k{q.mesh}" / q.path
        base = q.base == q.mesh
        root = nls if q.base == 2 else nlf
        if base and root is not None and (Path(root) / q.path / CHARGE).is_file():
            folder = (Path(root) / q.path).resolve()
            stages[q.mesh][folder] = Job(q, folder, None, True)
            return folder
        if folder.parent.resolve() != folder.parent:
            raise ValueError(f"unexpected path link at {folder.parent}")
        if folder.is_symlink():
            target = folder.resolve()
            name = target.parent.name
            if q.index or name not in p.tasks or target != folder.parents[1] / name / "00":
                raise ValueError(f"invalid shared folder {folder}")
            t = p.tasks[name]
            owner = replace(q, task=t, radius=t[1].atoms.get_distance(*t[3]))
            if owner.deck() != q.deck():
                raise ValueError(f"shared deck mismatch at {folder}")
            q, folder = owner, target
        if q.index == 0:
            key = hashlib.sha256(q.deck().encode()).hexdigest()
            owner = owners.setdefault(key, folder)
            if folder != owner and not folder.exists():
                links[folder] = owner
                return owner
        if folder not in stages[q.mesh]:
            source = None if base else add(replace(q, mesh=q.mesh - 2))
            stages[q.mesh][folder] = Job(q, folder, source)
        return folder

    # Prefer the original owner of a populated work directory on resume.
    def missing(q):
        f = p.work / f"k{q.mesh}" / q.path
        return not (f.exists() or f.is_symlink())

    for point in sorted(p.points, key=missing):
        add(point)
    return [list(stages[k].values()) for k in sorted(stages)], links


def _digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _charge(file, c):
    """Check reciprocal lattice, grid dimensions and integrated electron count."""
    import h5py

    cell = c.atoms.cell.array
    n = sum(qe.ELECTRONS[s] for s in c.atoms.get_chemical_symbols())
    with h5py.File(file, "r") as ds:
        count = int(ds.attrs["ngm_g"])
        miller, rho = ds["MillerIndices"], ds["rhotot_g"]
        basis = np.array([miller.attrs[f"bg{i}"] for i in (1, 2, 3)])
        if not (
            ds.attrs["nspin"] == 1
            and ds.attrs["gamma_only"].strip() == b".FALSE."
            and count > 0
            and miller.shape == (count, 3)
            and not np.any(miller[0])
            and rho.shape == (2 * count,)
            and np.isfinite(rho[:]).all()
            and np.allclose(
                basis, 2 * np.pi * qe.BOHR_A * np.linalg.inv(cell).T, atol=1e-8, rtol=1e-7
            )
            and abs(rho[0] * c.atoms.get_volume() / qe.BOHR_A**3 - n) < 1e-5
            and abs(rho[1]) < 1e-10
        ):
            raise ValueError(f"invalid density restart {file}")
    return _digest(file)


def _verify(job, seed):
    """Validate the actual SCF and its outgoing charge before releasing dependents."""
    q, folder = job.point, job.folder
    _, c, _, pair, _ = q.task
    if (folder / "pw.in").read_bytes() != q.deck().encode():
        raise ValueError(f"unexpected deck at {folder}")
    if seed is not None:
        record = refined_pw.read_point(folder, c, pair, q.radius, q.mesh)
        if record["seed"] != seed:
            raise ValueError(f"starting charge mismatch at {folder}")
    else:
        refined_pw._check_upf(folder / "pseudo", c)
        record = approach.read_point(refined_pw._xml(folder), c, pair, q.radius, q.mesh)
        log = (folder / "pw.log").read_text()
        if log.count("JOB DONE.") != 1 or "initial density is read from file" in log:
            raise ValueError(f"invalid cold start at {folder}")
    if not np.isfinite(record["energy_ha"]):
        raise ValueError(f"nonfinite energy at {folder}")
    digest = _charge(folder / CHARGE, c)
    stamp = folder / "checkpoint.json"
    proof = dict(
        mesh=q.mesh,
        charge=digest,
        seed=seed,
        deck=_digest(folder / "pw.in"),
        log=_digest(folder / "pw.log"),
        xml=hashlib.sha256(refined_pw._xml(folder)).hexdigest(),
    )
    if stamp.exists():
        if json.loads(stamp.read_bytes()) != proof:
            raise ValueError(f"checkpoint mismatch at {folder}")
    elif not job.external:
        study.save_json(stamp.with_suffix(".tmp"), proof)
        stamp.with_suffix(".tmp").replace(stamp)
    return digest


def _existing(job, seed):
    folder = job.folder
    deck = folder / "pw.in"
    if deck.exists() and deck.read_bytes() != job.point.deck().encode():
        raise ValueError(f"conflicting deck in {folder}")
    if (folder / "seed.json").exists() and json.loads((folder / "seed.json").read_bytes()) != seed:
        raise ValueError(f"conflicting seed in {folder}")
    log = folder / "pw.log"
    if job.external or (folder / "checkpoint.json").exists():
        digest = _verify(job, seed)
        _release_buffers(job)
        return digest
    if (
        not log.is_file()
        or "JOB DONE." not in log.read_text(errors="replace")
        or not (folder / CHARGE).is_file()
        or (seed is not None and not (folder / "seed.json").is_file())
    ):
        return None
    try:
        xml = fromstring(refined_pw._xml(folder))
    except (FileNotFoundError, ParseError):
        return None
    if (
        xml.findtext("exit_status") != "0"
        or xml.findtext("output/convergence_info/scf_conv/convergence_achieved") != "true"
    ):
        return None
    digest = _verify(job, seed)
    _release_buffers(job)
    return digest


def _release_buffers(job):
    """Remove only wavefunctions generated in queue-owned spill directories.

    The next mesh starts solely from a verified density. Never clean an
    external seed, an unmarked directory or an interactive user's files.
    """
    folder = job.folder
    marker = folder / ".cf-spill"
    if job.external or not marker.is_file() or marker.is_symlink():
        return
    if (
        refined_pw.storage(job.point.mesh) != "medium"
        or marker.read_text() != _digest(folder / "pw.in")
        or (folder / "cf.save").is_symlink()
    ):
        raise ValueError(f"unrecognized spill directory {folder}")
    for base, pattern in ((folder, r"cf\.wfc\d+"), (folder / "cf.save", r"wfc\d+\.(?:dat|hdf5)")):
        if base.is_dir():
            for path in base.iterdir():
                if re.fullmatch(pattern, path.name) and not path.is_symlink() and path.is_file():
                    path.unlink()
    marker.unlink()


def _start(job, seed, exe, pseudo):
    folder = job.folder
    if folder.exists() and {x.name for x in folder.iterdir()} <= {"seed.json", "cf.xml"}:
        # The first sweep may already have staged a verified seed digest
        # and the still-dangling cf.xml -> cf.save/data-file-schema.xml.
        alias = folder / "cf.xml"
        if (
            alias.exists()
            or (alias.is_symlink() and alias.resolve() != folder / SCHEMA)
            or (folder / "seed.json").is_symlink()
        ):
            raise ValueError(f"unrecognized staged files in {folder}")
    elif folder.exists():
        # Retain partial output and failure logs for inspection. Never reuse
        # a previous charge that a failed child may already have overwritten.
        if not (folder / "pw.in").exists():
            raise ValueError(f"unrecognized work directory {folder}")
        _release_buffers(job)
        folder.rename(folder.with_name(f".{folder.name}.partial-{time.time_ns()}"))
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "pw.in").write_text(job.point.deck())
    if refined_pw.storage(job.point.mesh) == "medium":
        (folder / ".cf-spill").write_text(_digest(folder / "pw.in"))
    (folder / "pseudo").symlink_to(pseudo, target_is_directory=True)
    if seed is not None:
        (folder / CHARGE).parent.mkdir()
        shutil.copyfile(job.source / CHARGE, folder / CHARGE)
        if _digest(folder / CHARGE) != seed["sha256"]:
            raise ValueError(f"starting charge changed at {job.source}")
        if not (folder / "seed.json").exists():
            study.save_json(folder / "seed.json", seed)
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        MKL_NUM_THREADS="1",
    )
    with (folder / "pw.log").open("w") as log:
        return subprocess.Popen(
            [exe, "-in", "pw.in"],
            cwd=folder,
            env=env,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=not _supervised(),
        )


def estimate_gib(mesh):
    """Conservative scheduling estimate, including wavefunction storage."""
    if refined_pw.storage(mesh) == "medium":
        # File-backed waves, with allowance for per-k eigenvalues and indices.
        return 5.5 + 0.25 * (mesh / 12) ** 3
    return 1.5 + 0.5 * (mesh / 4) ** 3


def _orbit_count(group, mesh):
    """Burnside count on odd triples modulo 2*mesh, for an even shifted mesh."""
    total = 0
    for g in group:
        # Each positive signed cycle has one free coordinate. A negative
        # cycle requires x = -x, impossible at odd x when mesh is even.
        unseen = {1, 2, 3}
        fixed = 1
        while unseen:
            i = next(iter(unseen))
            sign = 1
            while i in unseen:
                unseen.remove(i)
                j = g[i - 1]
                if j < 0:
                    sign = -sign
                i = abs(j)
            fixed *= mesh if sign == 1 else 0
        total += fixed
    return total // len(group)


def _spill_kpoints(old, mesh):
    """Predict irreducible points from the last SCF only for checked symmetries.

    The job retains the cell, atoms and offset. A signed permutation preserves
    every one of these cubic meshes. Fractional translations affect phases
    but do not change the orbit of a wave vector. If the crystal rotations
    cannot be confirmed, keep the original time-reversal-only allowance.
    """
    fallback = mesh**3 // 2
    bands = old.find("output/band_structure")
    grid = old.find("output/band_structure/starting_k_points/monkhorst_pack")
    if (
        mesh % 2
        or grid is None
        or any(grid.get(f"nk{i}") != str(mesh - 2) or grid.get(f"k{i}") != "1" for i in (1, 2, 3))
    ):
        return fallback
    if any(bands.findtext(k) != "false" for k in ("lsda", "noncolin")) or any(
        old.findtext("input/symmetry_flags/" + k) != "false" for k in ("nosym", "noinv", "no_t_rev")
    ):
        return fallback
    ops = [
        s
        for s in old.findall("output/symmetries/symmetry")
        if s.findtext("info") == "crystal_symmetry"
    ]
    if not ops or old.findtext("output/symmetries/nsym") != str(len(ops)):
        return fallback
    group = set()
    for op in ops:
        try:
            values = [float(x) for x in op.findtext("rotation", "").split()]
        except ValueError:
            return fallback
        if len(values) != 9 or any(x not in (-1, 0, 1) for x in values):
            return fallback
        perm = []
        for i in range(0, 9, 3):
            row = [j * int(x) for j, x in enumerate(values[i : i + 3], 1) if x]
            if len(row) != 1:
                return fallback
            perm.append(row[0])
        if {abs(i) for i in perm} != {1, 2, 3}:
            return fallback
        group.add(tuple(perm))
        group.add(tuple(-i for i in perm))  # time reversal
    for a in group:
        for b in group:
            if tuple(b[i - 1] if i > 0 else -b[-i - 1] for i in a) not in group:
                return fallback
    if bands.findtext("nks") != str(_orbit_count(group, mesh - 2)):
        return fallback
    return _orbit_count(group, mesh)


def spill_gib(job):
    """Space for distributed and portable wavefunctions at the same time."""
    m = job.point.mesh
    if refined_pw.storage(m) != "medium":
        return 0.0
    old = fromstring(refined_pw._xml(job.source))
    npw = int(old.findtext("output/basis_set/npwx"))
    nbnd = int(old.findtext("output/band_structure/nbnd"))
    if min(npw, nbnd) <= 0:
        raise ValueError("invalid wavefunction dimensions")
    # Retain headroom for changes in npwx, two concurrent wavefunction
    # formats and metadata. This estimate never reduces the host disk floor.
    return 1 + 3 * 16 * npw * nbnd * _spill_kpoints(old, m) / 2**30


def _rss_gib(active):
    """Sample only this worker pool. A finished child may disappear during ps."""
    pids = [str(p.pid) for p in active if hasattr(p, "pid")]
    if not pids:
        return 0.0
    try:
        ps = subprocess.run(
            ["ps", "-o", "rss=", "-p", ",".join(pids)],
            capture_output=True,
            timeout=5,
            check=False,
        )
        return sum(int(value) for value in ps.stdout.split()) / 2**20
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        raise HostPressure("unable to measure worker memory") from exc


def _pressure():
    if sys.platform == "darwin":
        try:
            return (
                int(
                    subprocess.check_output(
                        ["/usr/sbin/sysctl", "-n", "kern.memorystatus_vm_pressure_level"],
                        timeout=3,
                        stderr=subprocess.DEVNULL,
                    )
                )
                != 1
            )
        except (OSError, ValueError, subprocess.SubprocessError):
            return True
    return False


def _signal_worker(proc, sig):
    if _supervised():
        proc.send_signal(sig)
    else:
        os.killpg(proc.pid, sig)


def _stop(active):
    for proc in active:
        if proc.poll() is None:
            try:
                _signal_worker(proc, signal.SIGTERM)
            except ProcessLookupError:
                pass
    for proc in active:
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            try:
                _signal_worker(proc, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.wait()


def run(
    p,
    *,
    pw="pw.x",
    pseudo,
    nls=None,
    nlf=None,
    cold=False,
    jobs=1,
    memory_gib=16,
    disk_gib=5,
    limit=None,
    pressure=True,
    one_path=False,
):
    """Return the number of newly completed SCFs. Stop cleanly at a limit or finish file."""
    if (
        type(jobs) is not int
        or jobs < 1
        or not math.isfinite(memory_gib)
        or memory_gib <= 0
        or not math.isfinite(disk_gib)
        or disk_gib < 0
        or (limit is not None and (type(limit) is not int or limit < 1))
    ):
        raise ValueError("invalid job, memory, disk or SCF limit")
    exe = shutil.which(pw)
    if not exe:
        raise FileNotFoundError(pw)
    exe = str(Path(exe).resolve())
    pseudo = Path(pseudo).resolve()
    qe.potentials(pseudo)
    p.work.mkdir(parents=True, exist_ok=True)
    active = {}
    charges = {}
    started = 0
    with (p.work / ".refined-queue.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        stages, links = _stages(p, nls, nlf)
        for alias, owner in links.items():
            alias.parent.mkdir(parents=True, exist_ok=True)
            alias.symlink_to(os.path.relpath(owner, alias.parent), target_is_directory=True)
        if one_path:
            # Resolve shared equilibrium owners over the whole plan, then
            # restrict verification and launches to this path and its seeds.
            target = p.points[0].task[0]
            needed = {
                (p.work / f"k{q.mesh}" / q.path).resolve() for q in p.points if q.task[0] == target
            }
            for stage in reversed(stages):
                stage[:] = [job for job in stage if job.folder in needed]
                needed.update(job.source for job in stage if job.source is not None)
        try:
            for stage in stages:
                pending = []
                for job in stage:
                    seed = (
                        None
                        if job.source is None
                        else dict(mesh=job.point.mesh - 2, sha256=charges[job.source])
                    )
                    saved = _existing(job, seed)
                    if saved is not None:
                        charges[job.folder] = saved
                    elif seed is None and not cold:
                        raise FileNotFoundError(
                            f"supply a matching base restart or --cold for {job.folder}"
                        )
                    else:
                        # Also recover from abrupt termination before the prior cleanup.
                        _release_buffers(job)
                        pending.append((job, seed))
                pending.reverse()
                while pending or active:
                    for proc, (job, seed) in list(active.items()):
                        if proc.poll() is None:
                            continue
                        if proc.returncode:
                            raise subprocess.CalledProcessError(proc.returncode, proc.args)
                        charges[job.folder] = _verify(job, seed)
                        _release_buffers(job)
                        del active[proc]
                        print("completed", job.folder, flush=True)
                    cap = jobs
                    if (p.work / "jobs").exists():
                        cap = min(jobs, int((p.work / "jobs").read_text()))
                        if cap < 0:
                            raise ValueError("expected a nonnegative jobs cap")
                    high_pressure = pressure and _pressure()
                    if active and high_pressure:
                        raise HostPressure("stopping active calculations under memory pressure")
                    resident = _rss_gib(active)
                    if resident > memory_gib:
                        # The finally block reaps each remaining process group.
                        raise MemoryError(
                            f"QE workers used {resident:.2f} GiB, limit {memory_gib:g}"
                        )
                    stop = (p.work / "finish").exists() or (limit is not None and started >= limit)
                    if stop and not active:
                        return started
                    if pending and not stop:
                        job, seed = pending[-1]
                        budget = estimate_gib(job.point.mesh)
                        if budget > memory_gib:
                            raise ValueError(f"one k{job.point.mesh} job needs {budget:g} GiB")
                        if (
                            len(active) < cap
                            and max(len(active) * budget, resident) + budget <= memory_gib
                            and not high_pressure
                        ):
                            reserve = disk_gib + spill_gib(job)
                            reserve += sum(spill_gib(j) for j, _ in active.values())
                            if shutil.disk_usage(p.work).free < reserve * 2**30:
                                raise DiskReserve(reserve)
                            pending.pop()
                            print("launch", job.folder, flush=True)
                            proc = _start(job, seed, exe, pseudo)
                            active[proc] = job, seed
                            started += 1
                            continue
                    if active or pending:
                        time.sleep(POLL)
        finally:
            _stop(active)
            # The solver must be gone before reclaiming its temporary waves.
            # Leaving these until the next launch can block its disk check.
            for job, _ in active.values():
                _release_buffers(job)
    return started


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--pseudo", type=Path)
    parser.add_argument("--pw", default="pw.x")
    parser.add_argument("--nls", type=Path)
    parser.add_argument("--nlf", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--limit", type=int, help="maximum number of new SCFs")
    parser.add_argument("--memory-gib", type=float, default=16)
    parser.add_argument("--disk-gib", type=float, default=5)
    parser.add_argument("--name", action="append")
    parser.add_argument("--mesh", type=int)
    parser.add_argument("--cold", action="store_true")
    parser.add_argument("--no-pressure", action="store_false", dest="pressure")
    parser.add_argument("--list", action="store_true")
    args = vars(parser.parse_args(argv))
    p = plan(args.pop("work"), names=args.pop("name"), mesh=args.pop("mesh"))
    if args.pop("list"):
        for q in p.points:
            print(f"k{q.mesh}", q.path)
        return

    if args["pseudo"] is None:
        parser.error("--pseudo is required unless listing")

    def terminate(*_):
        raise SystemExit(143)

    old = signal.signal(signal.SIGTERM, terminate)
    try:
        run(p, **args)
    finally:
        signal.signal(signal.SIGTERM, old)


if __name__ == "__main__":
    main()
