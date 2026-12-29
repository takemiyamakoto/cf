"""Wait for macOS memory headroom, then supervise one serial outer-grid scan.

Only the standard library loads while idle. A warning stops the entire
private process group, including the replay and any live pw.x process.
Completed calculations survive. An explicit finish file stops the guard.
"""

import argparse
import fcntl
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

POLL = 3
IDLE = 30
QUIET = 120
RETRY = 75


def pressure():
    """Unknown readings are unsafe. Only normal pressure permits computation."""
    try:
        value = subprocess.check_output(
            ["/usr/sbin/sysctl", "-n", "kern.memorystatus_vm_pressure_level"],
            timeout=3,
            stderr=subprocess.DEVNULL,
        )
        return int(value) != 1
    except (ValueError, OSError, subprocess.SubprocessError):
        return True


def rss_gib(pid):
    """Include the supervisor, scanner, solver and any inherited helpers."""
    rows = subprocess.check_output(["ps", "-axo", "pid=,pgid=,rss="], timeout=5)
    total = 0
    found = False
    for line in rows.splitlines():
        proc, group, rss = map(int, line.split())
        if proc == os.getpid() or group == pid:
            total += rss
            found |= proc == pid and group == pid
    if not found:
        raise ValueError("missing scan process group")
    return total / 2**20


def reason(args, *, running=False):
    if pressure():
        return "memory pressure or unavailable pressure reading"
    reserve = args.work / ".reserve"
    floor = args.disk_gib
    if not running and reserve.exists():
        floor = max(floor, float(reserve.read_text()))
    if shutil.disk_usage(args.work).free < floor * 2**30:
        return "low disk space"
    if not running and os.getloadavg()[0] > 2 * (os.cpu_count() or 1):
        return "heavy CPU load"
    return None


def stop(proc):
    # A killed or wedged scan must not leave a solver behind. All group
    # members were started in a new session by this supervisor.
    try:
        os.killpg(proc.pid, signal.SIGTERM)
    except ProcessLookupError:
        pass
    try:
        proc.wait(timeout=8)
    except subprocess.TimeoutExpired:
        pass
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    proc.wait()


def command(args):
    return [
        sys.executable,
        "-u",
        "-m",
        "cf.refined_scan",
        "--work",
        str(args.work),
        "--root",
        str(args.root),
        "--cache",
        str(args.cache),
        "--nls",
        str(args.nls),
        "--nlf",
        str(args.nlf),
        "--pseudo",
        str(args.pseudo),
        "--pw",
        str(args.pw),
        "--jobs",
        "1",
        "--memory-gib",
        str(args.memory_gib),
        "--disk-gib",
        str(args.disk_gib),
        "--max-mesh",
        str(args.max_mesh),
        "--pathwise",
        "--verify",
    ]


def supervise(args):
    status = args.work / "guard.json"
    finish = args.work / "finish"
    peak = 0.0
    previous = None
    last = 0.0

    def log(state, note=None, pid=None):
        nonlocal previous, last
        key = state, note, pid
        if key == previous and time.monotonic() - last < 60:
            return
        if key != previous:
            print(time.strftime("%F %T"), state, note or "", pid or "", flush=True)
        data = dict(
            time=time.strftime("%FT%T%z"),
            supervisor=os.getpid(),
            scan=pid,
            state=state,
            reason=note,
            peak_gib=round(peak, 4),
            memory_gib=args.memory_gib,
            disk_gib=args.disk_gib,
            jobs=1,
        )
        tmp = status.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2) + "\n")
        tmp.replace(status)
        previous, last = key, time.monotonic()

    env = dict(
        os.environ,
        CF_SCAN_PARENT=str(os.getpid()),
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
    )
    clear = None
    while not finish.exists():
        blocked = reason(args)
        if blocked:
            clear = None
            log("waiting", blocked)
        else:
            if clear is None:
                clear = time.monotonic()
            if time.monotonic() - clear >= QUIET:
                (args.work / ".reserve").unlink(missing_ok=True)
                proc = subprocess.Popen(command(args), start_new_session=True, env=env)
                why = None
                try:
                    log("running", pid=proc.pid)
                    while proc.poll() is None:
                        if finish.exists():
                            why = "finish requested"
                            break
                        why = reason(args, running=True)
                        if why:
                            break
                        try:
                            rss = rss_gib(proc.pid)
                        except (OSError, ValueError, subprocess.SubprocessError):
                            if proc.poll() is None:
                                why = "memory sampling failed"
                            break
                        peak = max(peak, rss)
                        if rss > args.memory_gib:
                            why = "aggregate memory limit"
                            break
                        log("running", pid=proc.pid)
                        time.sleep(POLL)
                finally:
                    stop(proc)
                clear = None
                if why == "aggregate memory limit":
                    log("stopped", why)
                    return 2
                if not why and proc.returncode != RETRY:
                    code = proc.returncode
                    log("converged" if code == 0 else "stopped", f"scan exit {code}")
                    return code
                log("waiting", why or "scan requested a resource pause")
                continue
            log("waiting", "checking sustained headroom")
        time.sleep(IDLE)
    log("stopped", "finish requested")
    return 2


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "root", "cache", "nls", "nlf", "pseudo", "pw"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--memory-gib", type=float, default=8)
    p.add_argument("--disk-gib", type=float, default=16)
    p.add_argument("--max-mesh", type=int, default=80)
    args = p.parse_args()
    if sys.platform != "darwin":
        p.error("this supervisor requires macOS")
    if not (
        math.isfinite(args.memory_gib)
        and args.memory_gib >= 6
        and math.isfinite(args.disk_gib)
        and args.disk_gib > 0
        and 4 <= args.max_mesh <= 80
        and args.max_mesh % 2 == 0
    ):
        p.error("invalid resource limits")
    if not all(x.is_dir() for x in (args.work, args.root, args.nls, args.nlf, args.pseudo)):
        p.error("missing work, archive or seed directory")
    if not os.access(args.pw, os.X_OK):
        p.error("solver executable missing")

    def terminate(*_):
        raise SystemExit(143)

    with (args.work / ".guard.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        signal.signal(signal.SIGTERM, terminate)
        raise SystemExit(supervise(args))


if __name__ == "__main__":
    main()
