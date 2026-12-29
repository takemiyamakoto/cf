"""Queue scheduling and restart tests with tiny stand-ins, never real DFT."""

import json
import subprocess
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest
from ase import Atoms

from cf import refined_queue as rq

XML = """<root><exit_status>0</exit_status><output><convergence_info><scf_conv>
<convergence_achieved>true</convergence_achieved></scf_conv></convergence_info></output></root>"""


@pytest.fixture
def queue(monkeypatch, tmp_path):
    def cell(symbol, name):
        return SimpleNamespace(
            name=name,
            atoms=Atoms(
                symbol + "H3",
                cell=np.eye(3) * 5,
                positions=[[0, 0, 0], [1, 1, 1], [1, 1, 3], [1, 3, 1]],
                pbc=True,
            ),
        )

    c, pd = cell("Ti", "TiD2"), cell("Pd", "PdD")
    tasks = [("one", c, 0.0, (1, 2), 1), ("two", c, 0.0, (1, 3), 1), ("pd", pd, 0.0, (1, 2), 1)]
    monkeypatch.setattr(rq.approach, "paths", lambda: iter(tasks))
    return rq.plan(tmp_path / "work")


def test_schedule_and_selection(queue):
    points = queue.points
    assert {q.mesh for q in points if q.task[0] == "pd"} == {6}
    assert {q.mesh for q in points if q.task[0] != "pd"} == {4}
    levels, links = rq._stages(queue, None, None)
    assert [stage[0].point.mesh for stage in levels] == [2, 4, 6]
    assert links == {queue.work / "k4/two/00": queue.work / "k4/one/00"}
    assert len([job for stage in levels for job in stage if job.source]) == len(points) - 1
    assert all(q.task[0] != "pd" for q in rq.plan(queue.work, mesh=4).points)
    assert {q.task[0] for q in rq.plan(queue.work, names="two", mesh=8).points} == {"two"}
    assert not queue.work.exists()
    for kw in (
        dict(mesh=3),
        dict(names="unknown"),
        dict(names=["one", "one"]),
        dict(names="pd", mesh=4),
    ):
        with pytest.raises(ValueError):
            rq.plan(queue.work, **kw)


@pytest.fixture
def fake(monkeypatch, tmp_path):
    # Exercise actual child launching and filesystem checkpoints with a
    # small script verifying that the input density was copied before launch.
    exe = tmp_path / "fake-pw"
    exe.write_text(
        """#!/bin/sh
set -eu
test "$1" = "-in" && test "$2" = "pw.in"
test "$OMP_NUM_THREADS" = "1"
mkdir -p cf.save
if grep -q 'startingpot=' pw.in; then
    test -s cf.save/charge-density.hdf5
    cp cf.save/charge-density.hdf5 copied
fi
cp pw.in cf.save/charge-density.hdf5
cat >cf.save/data-file-schema.xml <<'ENDXML'
"""
        + XML
        + """
ENDXML
echo JOB DONE.
"""
    )
    exe.chmod(0o755)
    monkeypatch.setattr(rq, "POLL", 0.01)
    monkeypatch.setattr(rq.qe, "potentials", lambda p: p.mkdir(exist_ok=True))
    monkeypatch.setattr(rq.refined_pw, "_check_upf", lambda *args: None)
    monkeypatch.setattr(rq.approach, "read_point", lambda *args: {"energy_ha": -1.0})
    monkeypatch.setattr(rq, "_charge", lambda path, c: rq._digest(path))

    def read(folder, c, pair, r, mesh):
        assert "JOB DONE." in (folder / "pw.log").read_text()
        assert (folder / rq.SCHEMA).read_text().strip() == XML
        return dict(energy_ha=-1.0, seed=json.loads((folder / "seed.json").read_bytes()))

    monkeypatch.setattr(rq.refined_pw, "read_point", read)
    return dict(pw=exe, pseudo=tmp_path / "pseudo", disk_gib=0, pressure=False)


def test_restart_alias_and_chain_integrity(queue, fake):
    first = replace(queue, points=tuple(q for q in queue.points if q.mesh == 4 and q.index == 0))
    with pytest.raises(FileNotFoundError, match="cold"):
        rq.run(first, **fake)
    assert rq.run(first, **fake, cold=True, limit=1) == 1
    staged = queue.work / "k4/one/00"
    staged.mkdir(parents=True)
    (staged / "cf.xml").symlink_to(rq.SCHEMA)
    (staged / "seed.json").write_text(
        json.dumps(dict(mesh=2, sha256=rq._digest(queue.work / "k2/one/00" / rq.CHARGE)))
    )
    assert rq.run(first, **fake) == 1
    assert (staged / "cf.xml").samefile(staged / rq.SCHEMA)
    assert not list(staged.parent.glob(".00.partial-*"))
    root = queue.work
    assert (root / "k4/two/00").samefile(root / "k4/one/00")
    more = replace(first, points=(replace(first.points[1], mesh=6),))
    assert rq.run(more, **fake) == 1
    assert rq.run(more, **fake) == 0
    for k, from_dir, to_dir in [(2, "k2/one/00", "k4/one/00"), (4, "k4/one/00", "k6/two/00")]:
        seed = root / from_dir / rq.CHARGE
        dest = root / to_dir
        assert (dest / "copied").read_bytes() == seed.read_bytes()
        assert (dest / "copied").read_bytes() != (dest / rq.CHARGE).read_bytes()
        assert json.loads((dest / "seed.json").read_text()) == dict(mesh=k, sha256=rq._digest(seed))
    (root / "k4/one/00" / rq.CHARGE).write_bytes(b"changed restart")
    with pytest.raises(ValueError, match="checkpoint"):
        rq.run(more, **fake)


def test_external_seed_and_partial_retry(queue, fake, tmp_path):
    full = replace(queue, points=(queue.points[0],))
    assert rq.run(full, cold=True, limit=1, **fake) == 1
    base = queue.work / "k2"
    source = base / "one/00"
    before = {p: p.read_bytes() for p in source.rglob("*") if p.is_file()}
    p = replace(full, work=tmp_path.resolve() / "replay")
    dest = p.work / "k4/one/00"
    (dest / "cf.save").mkdir(parents=True)
    (dest / "pw.in").write_text(p.points[0].deck())
    (dest / "pw.log").write_text("JOB DONE.")
    (dest / rq.SCHEMA).write_text(XML.replace("true", "false"))
    (dest / rq.CHARGE).write_bytes(b"stale")
    (dest / "seed.json").write_text(json.dumps(dict(mesh=2, sha256=rq._digest(source / rq.CHARGE))))
    assert rq.run(p, nls=base, **fake) == 1
    assert len(list(dest.parent.glob(".00.partial-*"))) == 1
    assert before == {p: p.read_bytes() for p in source.rglob("*") if p.is_file()}
    (dest / "seed.json").write_text(json.dumps(dict(mesh=2, sha256="0" * 64)))
    with pytest.raises(ValueError, match="conflicting seed"):
        rq.run(p, nls=base, **fake)


def test_refuse_wrong_link_or_input(queue, fake):
    p = replace(queue, points=(queue.points[0],))
    folder = p.work / "k4/one/00"
    folder.parent.mkdir(parents=True)
    folder.symlink_to(p.work / "k4/pd/00", target_is_directory=True)
    with pytest.raises(ValueError, match="deck mismatch"):
        rq.run(p, cold=True, **fake)
    folder.unlink()
    root = p.work / "k2/one/00"
    root.mkdir(parents=True)
    (root / "pw.in").write_text("unrelated")
    with pytest.raises(ValueError, match="conflicting deck"):
        rq.run(p, cold=True, **fake)
    assert (root / "pw.in").read_text() == "unrelated"


def test_stopping_and_budget_guards(queue, fake):
    p = replace(queue, points=(queue.points[0],))
    p.work.mkdir()
    (p.work / "finish").touch()
    assert rq.run(p, cold=True, **fake) == 0
    (p.work / "finish").unlink()
    with (p.work / ".refined-queue.lock").open("a") as f:
        rq.fcntl.flock(f, rq.fcntl.LOCK_EX)
        with pytest.raises(BlockingIOError):
            rq.run(p, cold=True, **fake)
    assert rq.estimate_gib(8) > rq.estimate_gib(6) > rq.estimate_gib(4)
    with pytest.raises(ValueError, match="GiB"):
        rq.run(p, cold=True, memory_gib=0.5, **fake)
    with pytest.raises(OSError, match="disk"):
        rq.run(p, cold=True, **dict(fake, disk_gib=1e9))
    fake["pw"].write_text("#!/bin/sh\nexit 7\n")
    with pytest.raises(subprocess.CalledProcessError) as e:
        rq.run(p, cold=True, **fake)
    assert e.value.returncode == 7


def test_restart_density_geometry(tmp_path, queue):
    h5py = pytest.importorskip("h5py")
    c = queue.points[0].task[1]
    path = tmp_path / "charge-density.hdf5"
    with h5py.File(path, "w") as f:
        f.attrs.update(dict(ngm_g=2, nspin=1, gamma_only=np.bytes_(".FALSE.")))
        m = f.create_dataset("MillerIndices", data=[[0, 0, 0], [1, 0, 0]])
        for i, row in enumerate(np.linalg.inv(c.atoms.cell.array).T, 1):
            m.attrs[f"bg{i}"] = row * 2 * np.pi * rq.qe.BOHR_A
        f["rhotot_g"] = [15 * rq.qe.BOHR_A**3 / c.atoms.get_volume(), 0.0, 0.0, 0.0]
    assert rq._charge(path, c) == rq._digest(path)
    with h5py.File(path, "a") as f:
        f["rhotot_g"][0] *= 1.05
    with pytest.raises(ValueError, match="density"):
        rq._charge(path, c)


@pytest.mark.parametrize(
    "jobs,file_cap,ram,expected", [(5, 2, 100, 2), (2, 8, 100, 2), (5, 5, 3, 1)]
)
def test_pause_and_concurrency_controls(queue, fake, monkeypatch, jobs, file_cap, ram, expected):
    queue = replace(queue, points=queue.points[:4])
    queue.work.mkdir()
    path = queue.work / "jobs"
    path.write_text("0")
    running = set()
    peaks = []
    polls = []

    class Child:
        returncode = 0
        remaining = 5

        def poll(self):
            self.remaining -= 1
            if self.remaining:
                return None
            running.remove(self)
            return 0

    def start(*args):
        assert len(polls) >= 3
        child = Child()
        running.add(child)
        peaks.append(len(running))
        return child

    def pressure():
        polls.append(1)
        if len(polls) == 1:
            path.write_text(str(file_cap))
        return len(polls) == 2

    monkeypatch.setattr(rq, "_pressure", pressure)
    monkeypatch.setattr(rq, "_start", start)
    monkeypatch.setattr(rq, "_verify", lambda *a: "0" * 64)
    assert rq.run(queue, jobs=jobs, cold=True, memory_gib=ram, **dict(fake, pressure=True)) == 8
    assert max(peaks) == expected
    assert not running


def test_cleanup_reaps_children(monkeypatch):
    calls = []

    class Child:
        pid = 1234

        def poll(self):
            return None

        def wait(self, timeout=None):
            if timeout is not None:
                raise subprocess.TimeoutExpired("fake-pw", timeout)
            calls.append("reaped")

    monkeypatch.setattr(rq.os, "killpg", lambda pid, sig: calls.append((pid, sig)))
    rq._stop([Child()])
    assert calls == [(1234, rq.signal.SIGTERM), (1234, rq.signal.SIGKILL), "reaped"]


def test_aggregate_resident_memory(monkeypatch):
    pool = [SimpleNamespace(pid=115), SimpleNamespace(pid=316)]

    def ps(args, **kwargs):
        assert args[-1] == "115,316"
        return SimpleNamespace(stdout=b" 1048576\n 524288\n")

    monkeypatch.setattr(subprocess, "run", ps)
    assert rq._rss_gib(pool) == pytest.approx(1.5)
    assert rq._rss_gib([]) == 0.0


def test_over_budget_reaps_running_jobs(queue, fake, monkeypatch):
    stopped = []

    class Worker:
        def poll(self):
            return None

    worker = Worker()
    monkeypatch.setattr(rq, "_start", lambda *args: worker)
    monkeypatch.setattr(rq, "_stop", lambda active: stopped.extend(active))
    monkeypatch.setattr(rq, "_rss_gib", lambda active: 20.0 if active else 0.0)
    with pytest.raises(MemoryError, match="QE workers"):
        rq.run(queue, cold=True, **fake)
    assert stopped == [worker]
