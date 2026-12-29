"""Show which changes in the finite nuclear basis still affect the rates."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from .inner_figure import _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE

LABELS = {
    "selection": "Extra compact functions, enlarged clusters",
    "closed_widths": "Closed-channel widths",
    "compact": "Compact functions, original clusters",
    "open_widths_28": "Open-channel widths at 28 fm",
    "intrinsic": "Internal cluster states",
    "radius_15": "Join radius with 15 open widths",
    "radius_19": "Join radius with 19 open widths",
    "open_widths_26": "Open-channel widths at 26 fm",
}


def maxima(source):
    source = Path(source)
    driven = {r["series"]: r for r in _read(source / "stability.csv")}
    thermal = _read(source / "expanded/thermal_steps.csv")
    points = []
    for name in LABELS:
        row = driven[name]
        group = [r for r in thermal if r["series"] == name and r["case"] == row["final"]]
        if (
            len({r["material"] for r in group}) != 10
            or len(group) != 10
            or int(row["settings"]) != 180
            or any(int(r["tested"]) != 3 for r in [row, *group])
        ):
            raise ValueError(f"incomplete comparison for {name}")
        points.append(
            (float(row["max_change_pct"]), max(float(r["window_max_change_pct"]) for r in group))
        )
    if not np.all(np.isfinite(points)) or np.min(points) <= 0:
        raise ValueError("expected finite positive changes")
    return np.asarray(points)


def render(source, out):
    values = maxima(source)
    fig = Figure(figsize=(12.5, 6.45), facecolor="white")

    def text(x, y, label, color=INK, size=11, weight="normal", **kw):
        fig.text(x, y, label, color=color, size=size, weight=weight, va="center", **kw)

    text(0.035, 0.938, "Which nuclear changes still affect the rates?", size=19, weight="bold")
    text(
        0.035,
        0.876,
        "Largest percentage change over the last three increases in each scan. "
        "Both markers must stay below 1% to pass.",
        MUTED,
    )
    ax = fig.add_axes([0.382, 0.173, 0.407, 0.598])
    ax.set_xscale("log")
    ax.set_xlim(0.004, 160)
    ax.set_ylim(len(values) - 0.5, -0.5)
    ax.set_yticks([])
    ax.set_xticks([0.01, 0.1, 1, 10, 100], ["0.01%", "0.1%", "1%", "10%", "100%"])
    ax.tick_params(which="both", length=0, pad=8, colors=MUTED)
    ax.spines[:].set_visible(False)
    ax.axvspan(0.004, 1, color="#edf7f3")
    ax.grid(which="major", axis="x", color=GRID)
    ax.axvline(1, color=GREEN, lw=1.5)
    text(0.035, 0.805, "Nuclear parameter", weight="bold")
    text(0.382, 0.805, "Largest change across settings", weight="bold")
    for x, label, color in ((0.871, "Driven", BLUE), (0.963, "Thermal", ORANGE)):
        text(x, 0.805, label, color, weight="bold", ha="right")
    for i, (label, (a, b)) in enumerate(zip(LABELS.values(), values, strict=True)):
        y = 0.771 - 0.598 * (i + 0.5) / len(values)
        text(0.035, y, label, size=10.6)
        ax.plot([a, b], [i - 0.09, i + 0.09], color="#bac9d2", lw=2)
        for x, v, dy, marker, color in (
            (0.871, a, -0.09, "o", BLUE),
            (0.963, b, 0.09, "D", ORANGE),
        ):
            ax.scatter([v], [i + dy], marker=marker, s=64, c=color, ec="white", lw=1, zorder=3)
            text(x, y, f"{v:.3g}%", color, weight="bold", ha="right")
    text(
        0.035,
        0.055,
        "Driven tests cover 180 pulses and their spin contributions. Thermal tests cover ten "
        "structures at 100 K and 300 K, including each partial rate.",
        MUTED,
        10,
    )
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    folder = parser.parse_args().source
    render(folder, folder / "sensitivity.png")
