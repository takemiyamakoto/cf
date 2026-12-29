"""Test stability along individual nuclear basis sequences at fixed crystal settings."""

import argparse
import math
from collections import defaultdict
from decimal import ROUND_CEILING, Decimal
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from . import study
from .inner_figure import NAMES, _number, _power, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE

KEY = ("material", "strain", "bond", "mesh", "variant", "phase_deg", "levels", "dx_a", "steps")
METRICS = ("gain", "j0_gain", "j2_gain", "events")
LOGS = tuple(f"log10_{m}" for m in METRICS)
CHANGES = tuple(f"{m}_change_pct" for m in METRICS)
WINDOW = 3
FAMILIES = {
    "nested": "Scalar cluster projections",
    "spinors": "S and D cluster waves",
    "expanded": "Expanded closed channels",
}
# Treat a 1% tie within rounding error of the archived log10 values conservatively.
LIMIT_PCT = 1.0 - 1.0e-11


def _sequence(scattering, cases):
    manifest = scattering / "sequence.csv"
    if manifest.exists():
        rows = _read(manifest)
    elif scattering.parent.name == "nested":
        rows = [
            dict(series="compact", case=r["case"], size=r["compact"])
            for r in _read(scattering / "convergence.csv")
        ]
    else:
        raise ValueError(f"{scattering.parent.name} requires scattering/sequence.csv")
    groups = defaultdict(list)
    for row in rows:
        name, case, size = row["series"], row["case"], int(row["size"])
        series = groups[name]
        if not name or case not in cases or case in {c for _, c in series}:
            raise ValueError("empty series, unknown case or repeated case within a series")
        if size < 0 or (series and size <= series[-1][0]):
            raise ValueError(f"expected increasing sizes in {name}")
        series.append((size, case))
    if any(len(seq) < 2 for seq in groups.values()):
        raise ValueError("each series needs at least two sizes")
    return groups


def _key(r):
    return tuple(r[k] for k in KEY)


def _inputs(folder):
    """Demand the same direct pulse and discretization grid for every nuclear case."""
    direct = [r for r in _read(folder / "driven.csv") if r["variant"] == "direct"]
    primary = {_key(r): r for r in direct}
    if not primary or len(primary) != len(direct):
        raise ValueError("empty or duplicated direct grid")
    scattering = folder / "scattering"
    names = [r["case"] for r in _read(scattering / "convergence.csv")]
    models = {name: {} for name in names}
    if "primary" not in models or len(models) != len(names):
        raise ValueError("expected unique scattering cases including primary")
    for row in _read(folder / "variations.csv"):
        case, key = row["case"], _key(row)
        if case not in models or key not in primary or key in models[case]:
            raise ValueError("unmatched or duplicated direct variation")
        values = np.array([float(row[k]) for k in LOGS])
        if not np.isfinite(values).all():
            raise ValueError("nonfinite gain or event count")
        if case == "primary":
            expected = [float(primary[key][k]) for k in LOGS]
            if not np.allclose(values, expected, rtol=0, atol=1e-9):
                raise ValueError("primary and direct replay disagree")
        models[case][key] = values
    if any(m.keys() != primary.keys() for m in models.values()):
        raise ValueError("incomplete direct variations")
    return _sequence(scattering, models), sorted(primary), models


def _best(keys, values):
    """Select on the final basis, after choosing the finest mesh for each path."""
    mesh = defaultdict(int)
    for key in keys:
        mesh[key[:3]] = max(mesh[key[:3]], int(key[3]))
    return max((k for k in keys if int(k[3]) == mesh[k[:3]]), key=lambda k: values[k][0])


def _stats(changes):
    # Each row is one setting at one increase. Compute maxima in linear units.
    worst = changes.reshape(-1, len(METRICS)).max(axis=0)
    result = {f"max_{k}": v for k, v in zip(CHANGES, worst, strict=True)}
    result["max_change_pct"] = worst.max()
    return result


def _passes(changes):
    return np.max(changes, axis=(0, 2)) < LIMIT_PCT


def assess(folder):
    """Return comparable tables for one model family, preserving the manifest order."""
    folder = Path(folder)
    groups, keys, models = _inputs(folder)
    by_material = defaultdict(list)
    for i, key in enumerate(keys):
        by_material[key[0]].append(i)
    tables = defaultdict(list)
    for series, sequence in groups.items():
        info = dict(model=folder.name, series=series)
        sizes, cases = zip(*sequence, strict=True)
        logs = np.array([[models[c][k] for k in keys] for c in cases])
        with np.errstate(over="raise"):
            change = 100 * np.abs(np.expm1(math.log(10) * np.diff(logs, axis=0)))
        for i, step in enumerate(change):
            header = dict(
                **info, prior=cases[i], prior_size=sizes[i], case=cases[i + 1], size=sizes[i + 1]
            )
            passed = _passes(change[i : i + 1])
            tables["steps"].append(
                dict(**header, settings=len(keys), passed=int(passed.sum()), **_stats(step))
            )
            for j, key in enumerate(keys):
                tables["comparison"].append(
                    header
                    | dict(zip(KEY, key, strict=True))
                    | dict(zip(LOGS, logs[i + 1, j], strict=True))
                    | dict(zip(CHANGES, step[j], strict=True))
                    | dict(step_below_one_percent=bool(passed[j]))
                )

        latest = models[cases[-1]]
        for material, indices in [(None, list(range(len(keys)))), *by_material.items()]:
            group = [keys[j] for j in indices]
            tail = change[-WINDOW:, indices, :]
            passed = _passes(tail)
            enough = len(tail) == WINDOW
            status = "insufficient"
            if enough:
                status = "stable" if passed.all() else "unstable"
            best = _best(group, latest)
            summary = dict(
                **info,
                final=cases[-1],
                size=sizes[-1],
                settings=len(group),
                increases=len(change),
                tested=len(tail),
                passed=int(passed.sum()) if enough else None,
                status=status,
                **_stats(tail),
                max_log10_gain=logs[-1, indices, 0].max(),
                series_max_log10_gain=logs[:, indices, 0].max(),
                **{f"preferred_{m}": v for m, v in zip(LOGS, latest[best], strict=True)},
            )
            if material is None:
                tables["stability"].append(summary)
                continue
            leader = dict(zip(KEY, best, strict=True))
            tables["crystals"].append(summary | leader)
            for size, case in sequence:
                tables["traces"].append(
                    dict(**info, case=case, size=size)
                    | leader
                    | dict(zip(LOGS, models[case][best], strict=True))
                )
    return tables


def _percent(x, *, conservative=False):
    if x == 0:
        return "0%"
    if x < 0.01:
        return "<0.01%"
    if conservative:
        # Round the displayed maximum upward without obscuring a passing change.
        if 0.99 < x < LIMIT_PCT:
            return "<1%"
        d = Decimal(str(x))
        if x >= 1.0e6:
            quantum = Decimal(1).scaleb(d.adjusted() - 2)
            return f"{d.quantize(quantum, rounding=ROUND_CEILING):.2e}%"
        quantum = Decimal("0.01") if x < 100 else Decimal(1)
        return f"{d.quantize(quantum, rounding=ROUND_CEILING):,f}%"
    if 0.995 <= x < LIMIT_PCT:
        return "<1%"
    if x >= 1.0e6:
        return f"{x:.2e}%"
    return f"{x:.2f}%" if x < 100 else f"{x:,.0f}%"


def _figure(summary, steps, traces, out):
    curves = defaultdict(list)
    for row in traces:
        curves[row["material"]].append(row)
    order = sorted(curves, key=lambda k: -curves[k][-1]["log10_gain"])
    top = len(range(0, len(order), 5))
    height = 4.9 + 2.05 * top
    expanded = summary["model"] == "expanded"
    limit = 10 if expanded else 8
    wide = max(14, 1.66 * min(len(steps), limit))
    fig = Figure(figsize=(wide, height), facecolor="white")

    def y(inches):
        return inches / height

    def text(x, inch, label, color=INK, size=11, weight="normal", **kwargs):
        fig.text(x, y(inch), label, va="center", color=color, size=size, weight=weight, **kwargs)

    family = FAMILIES[summary["model"]]
    axis = summary["series"].replace("_", " ")
    text(0.045, height - 0.43, "Fusion gain as the nuclear basis grows", size=20, weight="bold")
    text(
        0.045,
        height - 0.87,
        f"{family}  ·  Horizontal axis shows {axis} basis size. "
        "Drives maximize Q on the finest grids at the last size.",
        MUTED,
        11.5,
    )
    for index, name in enumerate(order):
        x = 0.072 + (index % 5) * 0.185
        bottom = height - 2.64 - (index // 5) * 2.05
        rows = curves[name]
        sizes = [r["size"] for r in rows]
        gain = np.array([r["log10_gain"] for r in rows])
        text(x - 0.01, bottom + 1.34, NAMES.get(name, name), weight="bold")
        text(x - 0.01, bottom + 1.06, f"Q = {_number(gain[-1])}", GREEN, 10.2, "bold")
        ax = fig.add_axes([x, y(bottom), 0.132, y(0.82)])
        lo, hi = math.floor(gain.min()), math.ceil(gain.max())
        if hi == lo:
            hi += 1
        gap = 0.14 * (hi - lo)
        ax.set_ylim(lo - gap, hi + gap)
        ax.set_yticks([lo, hi], [_power(lo), _power(hi)])
        ax.set_xticks([sizes[0], sizes[-1]])
        ax.grid(axis="y", color=GRID)
        ax.tick_params(length=0, labelsize=8.7, pad=2)
        ax.plot(sizes, gain, color=BLUE, lw=1.6, marker="o", markersize=3.7)
        ax.scatter(sizes[-1], gain[-1], color=GREEN, s=39, zorder=3, edgecolor="white")

    note = ""
    if len(steps) > limit:
        note = (
            "Showing the last ten increases. " if expanded else "Showing the last eight increases. "
        )
    steps = steps[-limit:]
    text(0.045, 3.64, "Largest change across all direct drives", size=14, weight="bold")
    text(
        0.045,
        3.28,
        note
        + (
            "Changes are rounded up for display. Green cells passed the 1% test before rounding."
            if expanded
            else "Each column compares a basis with the preceding size. Green cells show changes below 1%."
        ),
        MUTED,
        10.8,
    )
    table = fig.add_axes([0.045, y(1.02), 0.91, y(2.02)])
    table.set(xticks=[], yticks=[], xlim=(0, 1), ylim=(4.5, -0.55))
    labels = ("Basis size", "Total gain Q", "Spin-0 gain", "Spin-2 gain", "Reaction count")
    for i, label in enumerate(labels):
        table.text(0.012, i, label, weight="bold", va="center", color=INK, size=10.8)
    width = 0.8 / len(steps)
    for j, row in enumerate(steps):
        start = 0.2 + j * width
        center = start + width / 2
        table.text(
            center,
            0,
            f"{row['prior_size']} → {row['size']}",
            ha="center",
            va="center",
            weight="bold",
            color=INK,
            size=10.5,
        )
        for i, field in enumerate(CHANGES, 1):
            value = row[f"max_{field}"]
            ok = value < LIMIT_PCT
            table.add_patch(
                mpl.patches.Rectangle(
                    (start, i - 0.5),
                    width,
                    1,
                    fc="#E5F6F1" if ok else "#FFF2E9",
                    ec="white",
                    lw=1.6,
                )
            )
            table.text(
                center,
                i,
                _percent(value, conservative=expanded),
                ha="center",
                va="center",
                color=GREEN if ok else ORANGE,
                weight="bold",
                size=10.3,
            )

    if summary["status"] == "insufficient":
        status = "Fewer than three increases. Stability could not be tested."
    else:
        status = (
            f"{summary['passed']} of {summary['settings']} drives passed all four tests "
            "at each of the last three increases."
        )
    text(0.045, 0.69, status, size=11.3, weight="bold")
    text(
        0.045,
        0.34,
        "Q is fusion energy per unit of positive drive work. Break-even requires 1. "
        "The stability check covers only this basis sequence.",
        MUTED,
        10.6,
    )
    fig.savefig(out / "stability.png", dpi=145)


def render(source, out, series=("nested", "spinors")):
    source, out = Path(source), Path(out)
    if not series or len(set(series)) != len(series):
        raise ValueError("choose one or more distinct model families")
    tables = defaultdict(list)
    for family in series:
        for name, rows in assess(source / family).items():
            tables[name].extend(rows)
    out.mkdir(exist_ok=True, parents=True)
    for name, rows in tables.items():
        study.save_csv(out / (name + ".csv"), rows)

    summary = max(
        tables["stability"],
        key=lambda r: (tuple(FAMILIES).index(r["model"]), r["series"] == "compact"),
    )

    def select(name):
        return [
            r
            for r in tables[name]
            if (r["model"], r["series"]) == (summary["model"], summary["series"])
        ]

    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.axisbelow": True,
            "axes.spines.top": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
        }
    ):
        _figure(summary, select("steps"), select("traces"), out)
    return tables


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/resolved"))
    parser.add_argument("--out", type=Path, default=Path("results/resolved"))
    parser.add_argument(
        "--series",
        nargs="+",
        choices=tuple(FAMILIES),
        default=("nested", "spinors"),
        help="model folders to include",
    )
    render(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
