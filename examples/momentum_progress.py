"""Report consecutive momentum-grid passes using a completed rate comparison.

Run from the repository root. No numerical libraries or solver are needed.
"""

import argparse
import csv
import json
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


def factors(root, rows):
    """Signed log10 of the largest ratio on each step, checked against the percentages.

    A percentage relative to the coarser grid cannot show a fall beyond 100%.
    """
    rates = defaultdict(lambda: defaultdict(dict))
    for mode in MODES:
        for row in _rows(root, f"{mode}.csv"):
            if row["quadrature"] == "finest":
                setting = mode, row["case"], row["temperature_k"], row.get("phase_deg")
                rates[row["material"], row["path"]][int(row["mesh"])][setting] = [
                    float(v) for c, v in row.items() if c.startswith("log10_") and c.endswith("_s")
                ]
    result = {}
    for key, _, changes, _ in rows:
        result[key] = {}
        for k, percent in changes.items():
            old, new = rates[key][k - 2], rates[key][k]
            if not old or old.keys() != new.keys():
                raise ValueError(f"unmatched rates for {key} at {k}")
            logs = [b - a for s in old for a, b in zip(old[s], new[s], strict=True)]
            if not math.isclose(max(abs(10**d - 1) for d in logs) * 100, percent, rel_tol=1e-6):
                raise ValueError(f"rates disagree with steps for {key} at {k}")
            result[key][k] = max(logs, key=abs)
    return result


def _ratio(log):
    """Write a rise as × and a fall as ÷."""
    value = 10 ** abs(log)
    text = f"{value:.4g}"
    if value >= 1000:
        digits, power = f"{value:.1e}".split("e")
        text = f"{digits} × 10" + str(int(power)).translate(
            str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
        )
    return ("÷ " if log < 0 else "× ") + text


def minimum_work(root, rows):
    """Count direct SCFs outside the completed surfaces if every next step passes.

    The solver uses the same separation indices at every new mesh. At fixed
    crystal and strain only the equilibrium geometry (index zero) is shared.
    """
    counts = defaultdict(int)
    shared = defaultdict(set)
    available = defaultdict(int)
    for (material, name), mesh, _, streak in rows:
        path = root / "outer" / f"k{mesh}" / name / "surface.json"
        if not path.exists() and (mesh == 2 or (mesh == 4 and material in ("PdD", "PdD075"))):
            # The original surfaces are stored separately. Wait for the first extension.
            return None
        data = json.loads(path.read_text())
        kinds = [point["kind"] for point in data["points"]]
        if (
            data["mesh"] != mesh
            or data["material"] != material
            or not kinds
            or kinds[0] != "scf"
            or set(kinds) - {"scf", "symmetry"}
        ):
            raise ValueError(f"invalid electronic surface for {name}")
        geometry = material, data["strain"]
        available[geometry] = max(available[geometry], mesh)
        for i in range(1, REQUIRED - streak + 1):
            level = mesh + 2 * i
            counts[level] += kinds.count("scf") - 1
            shared[level].add(geometry)
    return {k: counts[k] + sum(available[g] < k for g in shared[k]) for k in sorted(counts)}


def render(root):
    marker = root / "scan.json"
    initial = marker.stat().st_mtime_ns if marker.exists() else None
    rows = progress(root)
    work = minimum_work(root, rows)
    ratios = factors(root, rows)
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
        "Percentages are relative to the coarser grid, so a fall can never exceed 100%. "
        "The factor beside each one gives the largest ratio on the same step, "
        "with × for a rise and ÷ for a fall.",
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
    if work:
        lines += [
            "",
            "## Minimum work beyond the completed paths",
            "",
            f"At least **{sum(work.values()):,}** direct electronic calculations are required "
            "beyond this snapshot if every next refinement passes. The count includes points "
            "already saved on incomplete paths. It counts a shared equilibrium geometry only "
            "once per grid and excludes points obtained by symmetry. Denser grids generally "
            "take longer per calculation.",
            "",
            "| Grid | Direct calculations |",
            "|---|---:|",
            *(f"| {k}³ | {n} |" for k, n in work.items()),
        ]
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
            + " | ".join(f"{k - 2}³ → {k}³ | Factor" for k in levels)
            + " | Consecutive passes | Earliest passing mesh |",
            "|---|" + "---:|" * (2 * len(levels) + 2),
        ]
    )
    for key, mesh, changes, streak in rows:
        name = key[1]
        cells = []
        for k in levels:
            if k not in changes:
                cells += ["—", "—"]
            else:
                v = changes[k]
                cells.append(f"**{v:.5g}%**" if v < LIMIT else f"{v:.5g}%")
                cells.append(_ratio(ratios[key][k]))
        target = f"{mesh + 2 * (REQUIRED - streak)}³" if streak < REQUIRED else "Passed"
        lines.append(f"| `{name}` | " + " | ".join(cells) + f" | {streak} | {target} |")
    return "\n".join(lines)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path("results/refined"))
    print(render(parser.parse_args().root))
