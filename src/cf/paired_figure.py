"""Plot the fixed-cluster radius scans and the numerical checks behind them."""

import argparse
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .inner_figure import _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE

RADII = range(22, 41)
CURVES = {
    (15, 15): (range(26, 31), BLUE, "o"),
    (16, 16): (range(31, 37), GREEN, "s"),
    (16, 17): (range(31, 37), ORANGE, "^"),
    (16, 18): (range(33, 37), "#7650A1", "D"),
}
ROWS = [*CURVES, (17, 17), (18, 18)]


def _key(row):
    return (int(row["entrance"]), int(row["products"])), int(row["split_fm"])


def _tables(source):
    passed = {}
    for row in _read(source / "screen.csv"):
        key = (*_key(row), int(row["J"]))
        ok = not (int(row["norm_failure"]) or int(row["energy_failure"]))
        if key in passed or str(ok) != row["accepted"]:
            raise ValueError(f"inconsistent screen at {key}")
        passed[key] = ok
    screen = {}
    for pair in ROWS:
        for s in RADII:
            if any((pair, s, j) not in passed for j in (0, 2)):
                raise ValueError(f"incomplete screen for {pair} at {s} fm")
            screen[pair, s] = passed[pair, s, 0] and passed[pair, s, 2]

    points = {}
    for row in _read(source / "convergence.csv"):
        if (int(row["grid"]), int(row["closed"])) != (9, 9):
            continue
        if row.get("product_start") and row["product_start"] != row["split_fm"]:
            continue
        key = pair, s = _key(row)
        if pair not in CURVES or s not in CURVES[pair][0]:
            continue
        total = float(row["sp_kev_b"]) + float(row["sn_kev_b"])
        if key in points or not screen[key] or not np.isfinite(total) or total <= 0:
            raise ValueError(f"invalid threshold result for {pair} at {s} fm")
        points[key] = total
    if len(points) != sum(len(r) for r, _, _ in CURVES.values()):
        raise ValueError("incomplete matching-radius scan")
    return points, screen


def _label(pair):
    return f"{pair[0]} / {pair[1]}"


def render(source, out):
    points, screen = _tables(Path(source) / "expanded/scattering")
    fig = Figure(figsize=(12.7, 8.9), facecolor="white")

    def text(x, y, label, *, size=11, color=INK, weight="normal", **kw):
        fig.text(x, y, label, va="center", fontsize=size, color=color, weight=weight, **kw)

    text(
        0.04,
        0.947,
        "The calculated D–D fusion S factor varies with the matching radius",
        size=19,
        weight="bold",
    )
    text(
        0.04,
        0.894,
        "Proton and neutron branches summed at zero energy. "
        "The internal grid (k = 9) and nine closed-channel widths are fixed.",
        color=MUTED,
    )
    text(0.04, 0.819, "Total S(0)  (keV·b)", size=12, weight="bold")
    text(0.96, 0.819, "Labels show entrance / product width counts", color=MUTED, ha="right")
    plot = fig.add_axes([0.111, 0.455, 0.858, 0.333])
    grid = fig.add_axes([0.111, 0.108, 0.858, 0.199])
    for ax in (plot, grid):
        ax.set_xlim(min(RADII) - 0.5, max(RADII) + 0.5)
        ax.set_xticks(RADII)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=7, colors=MUTED, labelsize=10.5)
    plot.set_ylim(64, 134)
    plot.set_yticks(range(70, 131, 10))
    plot.set_axisbelow(True)
    plot.grid(axis="y", color=GRID, linewidth=0.8)
    plot.set_xlabel("Matching radius (fm)", color=INK, labelpad=8, fontsize=11)
    for pair, (radii, color, marker) in CURVES.items():
        values = [points[pair, s] for s in radii]
        plot.plot(
            radii, values, color=color, marker=marker, ms=6.8, mec="white", mew=0.9, lw=2, zorder=4
        )
        first = pair == (15, 15)
        index = 0 if first else -1
        x, y = radii[index], values[index]
        yend = y + {(16, 16): -2.8, (16, 17): 3.3}.get(pair, 0)
        xe = x + (-0.8 if first else 0.8)
        plot.plot([x, xe], [y, yend], color=color, lw=1)
        plot.text(
            xe + (-0.15 if first else 0.15),
            yend,
            _label(pair),
            va="center",
            ha="right" if first else "left",
            color=color,
            weight="bold",
            fontsize=11,
            backgroundcolor="white",
        )
    start, end = (points[(15, 15), r] for r in (26, 30))
    plot.plot([26, 26, 30], [start, end, end], color=BLUE, lw=1, ls=(0, (3, 3)), zorder=1)
    plot.text(
        25.65,
        (start + end) / 2,
        f"{1 - end / start:.1%} decrease\nfrom 26 to 30 fm",
        color=BLUE,
        size=11,
        ha="right",
        va="center",
        linespacing=1.4,
        bbox=dict(fc="white", ec="none", pad=3),
    )
    a, b = (points[pair, 33] for pair in ((16, 16), (16, 18)))
    plot.plot([33, 33], [a, b], color=MUTED, lw=1.1, ls=(0, (3, 3)), zorder=1)
    plot.text(
        33.4,
        (a + b) / 2,
        f"{1 - b / a:.1%} decrease at 33 fm\nfrom 16 / 16 to 16 / 18",
        color=INK,
        size=10.8,
        va="center",
        linespacing=1.4,
        bbox=dict(fc="white", ec="none", pad=3),
    )

    text(0.04, 0.342, "Numerical checks at each radius", size=12, weight="bold")
    grid.set_ylim(len(ROWS) - 0.5, -0.5)
    grid.set_yticks(range(len(ROWS)), [_label(pair) for pair in ROWS], weight="bold")
    reject, accept = "#F0F3F6", "#C5DFDA"
    for row, pair in enumerate(ROWS):
        color = CURVES[pair][1] if pair in CURVES else MUTED
        grid.get_yticklabels()[row].set_color(color)
        for s in RADII:
            ok = screen[pair, s]
            grid.barh(row, 0.97, height=0.91, left=s - 0.485, color=accept if ok else reject)
            if not ok:
                grid.plot(s, row, "x", color="#8798A4", ms=4.8, mew=1.1)
            elif (pair, s) in points:
                grid.plot(s, row, CURVES[pair][2], color=color, ms=6.5, mec="white", mew=0.7)
    keys = [
        Line2D([], [], ls="", marker="x", color="#8798A4", label="Rejected"),
        Line2D([], [], ls="", marker="s", color=accept, ms=10, label="Passed"),
        Line2D([], [], ls="", marker="o", color=INK, label="Passed and plotted above"),
    ]
    fig.legend(
        handles=keys,
        loc="center right",
        bbox_to_anchor=(0.97, 0.342),
        ncol=3,
        handlelength=1,
        handletextpad=0.5,
        columnspacing=1.5,
        frameon=False,
        labelcolor=MUTED,
        fontsize=10.4,
    )
    text(
        0.04,
        0.027,
        "Both the overlap and shifted energy matrices must be positive definite "
        "for J = 0 and J = 2. Passing alone does not establish convergence.",
        size=10.2,
        color=MUTED,
    )
    fig.savefig(out, dpi=160)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path("results/paired"))
    folder = parser.parse_args().source
    render(folder, folder / "matching.png")
