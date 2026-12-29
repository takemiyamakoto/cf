"""The pressure supervisor should not load the simulation to decide to wait."""

import json
import os
import signal
import subprocess
import sys
from types import SimpleNamespace

import pytest

from cf import refined_guard as guard


@pytest.fixture
def args(tmp_path):
    return SimpleNamespace(
        **dict.fromkeys(("work", "root", "cache", "nls", "nlf", "pseudo", "pw"), tmp_path),
        memory_gib=8,
        disk_gib=16,
        max_mesh=80,
    )


@pytest.mark.parametrize("value,blocked", [(b"1", False), (b"2", True), (b"4", True), (b"?", True)])
def test_pressure_is_fail_closed(monkeypatch, value, blocked):
    monkeypatch.setattr(subprocess, "check_output", lambda *a, **kw: value)
    assert guard.pressure() is blocked

    def broken(*a, **kw):
        raise subprocess.TimeoutExpired("sysctl", 3)

    monkeypatch.setattr(subprocess, "check_output", broken)
    assert guard.pressure()


def test_group_memory_includes_parent_and_children(monkeypatch):
    rows = f"{os.getpid()} 1 1024\n997001 997001 2048\n997002 997001 4096\n997003 22 8192\n"
    monkeypatch.setattr(subprocess, "check_output", lambda *a, **kw: rows.encode())
    assert guard.rss_gib(997001) == pytest.approx(7 / 1024)
    with pytest.raises(ValueError):
        guard.rss_gib(22)


def test_space_for_scratch_and_host_load(monkeypatch, args):
    monkeypatch.setattr(guard, "pressure", lambda: False)
    monkeypatch.setattr(guard.shutil, "disk_usage", lambda _: SimpleNamespace(free=20 * 2**30))
    monkeypatch.setattr(os, "getloadavg", lambda: (0, 0, 0))
    assert guard.reason(args) is None
    (args.work / ".reserve").write_text("24")
    assert guard.reason(args) == "low disk space"
    assert not guard.reason(args, running=True)
    (args.work / ".reserve").unlink()
    monkeypatch.setattr(os, "getloadavg", lambda: (1e9, 0, 0))
    assert guard.reason(args) == "heavy CPU load"
    assert not guard.reason(args, running=True)


def test_wait_without_starting_scan(monkeypatch, args):
    def forbidden(*a, **kw):
        pytest.fail("launched while under pressure")

    monkeypatch.setattr(subprocess, "Popen", forbidden)
    monkeypatch.setattr(guard, "pressure", lambda: True)
    monkeypatch.setattr(guard.time, "sleep", lambda _: (args.work / "finish").touch())
    assert guard.supervise(args) == 2
    record = json.loads((args.work / "guard.json").read_text())
    assert record["state"] == "stopped" and record["scan"] is None


def test_warning_interrupts_process_group_then_waits_for_quiet(monkeypatch, args):
    # Do not launch a numerical job. Simulate a warning during one child,
    # a brief clear period and a second successful launch.
    events = iter([None, None, "pressure", None, "pressure", None, None])
    tick = [0]
    starts = []
    signals = []

    class Process:
        def __init__(self, cmd, env, start_new_session):
            assert env["OMP_NUM_THREADS"] == "1" and start_new_session
            assert cmd[cmd.index("--jobs") + 1] == "1"
            starts.append(tick[0])
            self.pid = 100 + len(starts)
            self.returncode = 0 if len(starts) == 2 else None

        def poll(self):
            return self.returncode

        def wait(self, timeout=None):
            if self.returncode is None:
                self.returncode = -15
            return self.returncode

    monkeypatch.setattr(guard, "reason", lambda *a, **kw: next(events))
    monkeypatch.setattr(guard, "QUIET", guard.IDLE)
    monkeypatch.setattr(guard.time, "monotonic", lambda: tick[0])
    monkeypatch.setattr(guard.time, "sleep", lambda n: tick.__setitem__(0, tick[0] + n))
    monkeypatch.setattr(subprocess, "Popen", Process)
    monkeypatch.setattr(os, "killpg", lambda pid, sig: signals.append((pid, sig)))
    assert guard.supervise(args) == 0
    assert starts == [guard.IDLE, 4 * guard.IDLE]
    assert signals[:2] == [(101, signal.SIGTERM), (101, signal.SIGKILL)]
    assert json.loads((args.work / "guard.json").read_text())["state"] == "converged"


def test_memory_trip_stops_without_retry(monkeypatch, args):
    # Use a real, idle, private child group to exercise cleanup.
    monkeypatch.setattr(
        guard, "command", lambda a: [sys.executable, "-S", "-c", "import time;time.sleep(60)"]
    )
    monkeypatch.setattr(guard, "reason", lambda *a, **kw: None)
    monkeypatch.setattr(guard, "QUIET", 0)
    pids = []

    def high(pid):
        pids.append(pid)
        return 9

    monkeypatch.setattr(guard, "rss_gib", high)
    assert guard.supervise(args) == 2
    assert len(pids) == 1
    with pytest.raises(ProcessLookupError):
        os.killpg(pids[0], 0)
    assert json.loads((args.work / "guard.json").read_text())["peak_gib"] == 9
