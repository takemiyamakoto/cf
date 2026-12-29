"""Report consecutive momentum-grid passes using a completed rate comparison.

Run from the repository root. No numerical libraries or solver are needed.
"""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

LIMIT = 1.0
REQUIRED = 3
MODES = ("driven", "thermal")


def _rows(root, filename):
    with (root / filename).open(newline="", encoding="utf8") as stream:
        yield from csv.DictReader(stream)


def progress(root):
    """Check both modes at fixed finest integration. Count only a trailing run of passes."""
    paths = defaultdict(dict)
    steps = defaultdict(dict)
    for row in _rows(root, "paths.csv"):
        if row["axis"] != "outer":
            continue
        key = row["material"], row["path"]
        mode = row["mode"]
        if mode in paths[key] or mode not in MODES or row["fixed"] != "finest":
            raise ValueError(f"invalid or repeated mode for {key}")
        paths[key][mode] = row
    for row in _rows(root, "steps.csv"):
        if row["axis"] != "outer":
            continue
        key = row["material"], row["path"]
        now = int(row["current"])
        index = now, row["mode"]
        value = float(row["max_change_pct"])
        if (
            key not in paths
            or index in steps[key]
            or row["fixed"] != "finest"
            or int(row["prior"]) != now - 2
            or not math.isfinite(value)
            or value < 0
            or row["passed"] != str(value < LIMIT)
        ):
            raise ValueError(f"invalid or repeated step at {key}, {index}")
        steps[key][index] = value
    result = []
    for key, by_mode in sorted(paths.items()):
        if set(by_mode) != set(MODES):
            raise ValueError(f"missing mode for {key}")
        mesh = int(by_mode["driven"]["current"])
        if mesh < 2 or mesh % 2 or int(by_mode["thermal"]["current"]) != mesh:
            raise ValueError(f"mismatched meshes for {key}")
        levels = range(4, mesh + 1, 2)
        if steps[key].keys() != {(k, mode) for k in levels for mode in MODES}:
            raise ValueError(f"incomplete mesh series for {key}")
        changes = {k: max(steps[key][k, mode] for mode in MODES) for k in levels}
        streak = 0
        for change in changes.values():
            streak = streak + 1 if change < LIMIT else 0
        if (streak >= REQUIRED) != all(r["status"] == "stable" for r in by_mode.values()):
            raise ValueError(f"status disagrees with steps for {key}")
        result.append((key, mesh, changes, streak))
    if not result:
        raise ValueError("no outer paths")
    return result


def render(root):
    marker = root / "scan.json"
    initial = marker.stat().st_mtime_ns if marker.exists() else None
    rows = progress(root)
    status = list(_rows(root, "coverage.csv"))
    best = max(
        (r for r in _rows(root, "leaders.csv") if r["selection"] == "latest"),
        key=lambda r: float(r["gain"]),
    )
    if initial is not None and marker.stat().st_mtime_ns != initial:
        raise ValueError("comparison changed while reading")
    if {r["material"] for r in status} != {key[0] for key, *_ in rows}:
        raise ValueError("material list disagrees with coverage")
    for row in status:
        selected = [n for (name, _), _, _, n in rows if name == row["material"]]
        if len(selected) != int(row["paths"]) or sum(n >= REQUIRED for n in selected) != int(
            row["outer_stable_paths"]
        ):
            raise ValueError("path counts disagree with coverage")
    good = sum(r["both_stable"] == "True" for r in status)
    largest = max(mesh for _, mesh, _, _ in rows)
    levels = range(4, largest + 1, 2)
    lines = [
        "# Momentum-grid progress",
        "",
        f"**{good} of {len(status)} crystals** meet the full electronic criterion. "
        f"The highest gain on the largest nuclear basis and latest available grids is "
        f"{float(best['gain']):.5g} in {best['material']}. Break-even requires 1.",
        "",
        "Each cell gives the largest percentage change in any of the nine rates "
        "over both modes and every nuclear solution at the finest inner grid. "
        "A dash means the comparison is unavailable. Bold values are below 1%. "
        "Each path requires three consecutive passes. A larger change resets the count.",
        "",
        "| Mesh | Complete paths | Paths passing this step | Paths with three consecutive passes |",
        "|---|---:|---:|---:|",
    ]
    for k in levels:
        completed = [steps for _, m, steps, _ in rows if m >= k]
        passes = sum(d[k] < LIMIT for d in completed)
        stable = sum(
            all(d.get(i, math.inf) < LIMIT for i in range(k - 4, k + 1, 2)) for d in completed
        )
        lines.append(f"| {k - 2}³ → {k}³ | {len(completed)}/{len(rows)} | {passes} | {stable} |")
    lines.extend(
        [
            "",
            "## Bond and strain comparisons",
            "",
            "Path names encode the crystal, fractional strain and indices of the moving pair. "
            "The earliest passing mesh assumes that every remaining step passes. "
            "It is a lower bound on the work still needed, with no guarantee of convergence.",
            "",
            "| Path | "
            + " | ".join(f"{k - 2}³ → {k}³" for k in levels)
            + " | Consecutive passes | Earliest passing mesh |",
            "|---|" + "---:|" * (len(levels) + 2),
        ]
    )
    for (_, name), mesh, changes, streak in rows:
        cells = []
        for k in levels:
            if k not in changes:
                cells.append("—")
            else:
                v = changes[k]
                cells.append(f"**{v:.5g}%**" if v < LIMIT else f"{v:.5g}%")
        target = f"{mesh + 2 * (REQUIRED - streak)}³" if streak < REQUIRED else "Passed"
        lines.append(f"| `{name}` | " + " | ".join(cells) + f" | {streak} | {target} |")
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("results/refined"))
    print(render(parser.parse_args().root))
