"""Run Makoto Learn's budgeted minimizer on a Python cost function."""

from __future__ import annotations

import hashlib
import os
import subprocess
from importlib.resources import files
from pathlib import Path

SOURCE = Path("crates/makoto-learn/src")
# Each call waits for an electronic calculation, so the bridge needs little optimization.
COMPILE = ("rustc", "--edition", "2021", "-C", "opt-level=1")
PARTS = ("minimize.rs", "minimize/block.rs", "minimize/regions.rs")


def checkout() -> Path:
    """Makoto source tree: $MAKOTO_ROOT, or a sibling of this repository."""
    root = os.environ.get("MAKOTO_ROOT")
    return Path(root) if root else Path(__file__).resolve().parents[4] / "makoto"


def digests(root: Path | None = None) -> dict[str, str]:
    base = (root or checkout()) / SOURCE
    return {p: hashlib.sha256((base / p).read_bytes()).hexdigest() for p in PARTS}


def build(folder, root: Path | None = None) -> Path:
    """Compile the bridge against the minimizer source. Needs only rustc."""
    folder = Path(folder).absolute()
    folder.mkdir(parents=True, exist_ok=True)
    source = ((root or checkout()) / SOURCE / "minimize.rs").resolve(strict=True)
    text = files(__package__).joinpath("bridge.rs").read_text("utf-8")
    main, exe = folder / "bridge.rs", folder / "learn"
    main.write_text(text.replace("@MINIMIZE@", source.as_posix()), encoding="utf-8")
    subprocess.run([*COMPILE, str(main), "-o", str(exe)], check=True)
    return exe


def minimize(exe, maxes, budget: int, cost) -> tuple[int, tuple[int, ...]]:
    """Return the lowest measured cost and its integer point in the box [0, maxes]."""
    if budget < 1 or not maxes or min(maxes) < 0:
        raise ValueError("expected a positive budget and nonnegative axis limits")
    command = [str(exe), *map(str, (budget, *maxes))]
    with subprocess.Popen(
        command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1
    ) as p:
        try:
            for line in p.stdout:
                kind, *values = line.split()
                values = tuple(map(int, values))
                if kind == "best":
                    return values[0], values[2:]
                reply = cost(values)
                if not isinstance(reply, int) or reply < 0:
                    raise ValueError("a cost must be a nonnegative integer")
                p.stdin.write(f"{reply}\n")
        finally:
            if p.poll() is None and p.stdin:
                p.stdin.close()
    raise RuntimeError(f"minimizer stopped early with status {p.returncode}")
