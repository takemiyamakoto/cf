"""Show the last electronic step beside the latest energy return per crystal."""

import argparse
import math
from collections import defaultdict
from pathlib import Path

from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from . import study
from .inner_figure import NAMES, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE


def data(root):
    coverage = {r["material"]: r for r in _read(root / "coverage.csv")}
    leaders = {r["material"]: r for r in _read(root / "leaders.csv") if r["selection"] == "latest"}
    if coverage.keys() != leaders.keys():
        raise ValueError("different materials in convergence and energy tables")
    steps = defaultdict(dict)
    for row in _read(root / "steps.csv"):
        key = row["material"], row["axis"]
        # Steps are ordered from coarse to fine separately for each path.
        steps[key][row["path"], row["mode"]] = float(row["max_change_pct"])
    for name, leader in sorted(leaders.items(), key=lambda item: -float(item[1]["gain"])):
        base = coverage[name]
        out = dict(
            material=name,
            paths=int(base["paths"]),
            gain=float(leader["gain"]),
            rate_s=float(leader["rate_s"]),
            mesh=int(leader["mesh"]),
            quadrature=leader["quadrature"],
        )
        for axis in ("inner", "outer"):
            group = steps[name, axis]
            if len(group) % 2:
                raise ValueError("missing mode in electronic comparison")
            out[axis + "_tested"] = len(group) // 2
            out[axis + "_last_pct"] = max(group.values(), default=None)
        out["both_stable"] = base["both_stable"]
        yield out


def _tick(n):
    return f"{10.0**n:g}%" if -3 <= n <= 3 else f"$10^{{{n}}}$%"


def render(root):
    root = Path(root)
    rows = list(data(root))
    if len(rows) != 10:
        raise ValueError("expected all ten materials")
    study.save_csv(root / "last_step.csv", rows)
    numbers = [
        math.log10(r[a + "_last_pct"])
        for a in ("inner", "outer")
        for r in rows
        if r[a + "_last_pct"]
    ]
    low, high = min(-1, math.floor(min(numbers))), max(1, math.ceil(max(numbers)))
    x = range(low, high + 1)
    fig = Figure(figsize=(12, 6.9), facecolor="white")
    ax = fig.add_axes((0.207, 0.171, 0.417, 0.615))
    fig.text(
        0.037,
        0.924,
        "Electronic grid sensitivity and energy return",
        fontsize=20,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.037,
        0.869,
        "Largest change in any rate on the last grid step, across the tested bonds, strains and nuclear solutions.",
        fontsize=11.5,
        color=MUTED,
    )
    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                color=GREEN,
                linestyle="none",
                markersize=7,
                label="Inner integration grid",
            ),
            Line2D(
                [],
                [],
                marker="D",
                color=ORANGE,
                linestyle="none",
                markersize=6,
                label="Outer k-point mesh",
            ),
            Line2D([], [], color=BLUE, linestyle="--", label="1% criterion"),
        ],
        loc="center left",
        bbox_to_anchor=(0.027, 0.818),
        ncol=3,
        fontsize=10,
        frameon=False,
        labelcolor=INK,
    )
    ax.set_xlim(low - 0.2, high + 0.24)
    ax.set_ylim(9.5, -0.5)
    ax.spines[:].set_visible(False)
    ax.set_xticks(x, [_tick(i) for i in x], color=MUTED, fontsize=9)
    ax.set_yticks(range(len(rows)), [NAMES[r["material"]] for r in rows], color=INK, fontsize=11)
    ax.tick_params(length=0, pad=9)
    ax.grid(axis="x", color=GRID, lw=0.65, zorder=0)
    ax.axvline(0, ls="--", lw=1.35, color=BLUE)
    for xx, txt in ((0.702, "Inner"), (0.782, "Outer"), (0.905, "Gain Q")):
        fig.text(xx, 0.806, txt, color=INK, fontsize=10, ha="center", weight="bold")
    for i, r in enumerate(rows):
        yy = 0.171 + 0.615 * (9.5 - i) / 10
        if i % 2 == 0:
            fig.add_artist(
                Rectangle(
                    (0.035, yy - 0.029),
                    0.93,
                    0.058,
                    facecolor="#F4F7FA",
                    edgecolor="none",
                    zorder=-1,
                )
            )
        for n, axis, color, marker in ((0, "inner", GREEN, "o"), (1, "outer", ORANGE, "D")):
            v = r[axis + "_last_pct"]
            if v:
                ax.plot(
                    math.log10(v),
                    i,
                    marker=marker,
                    ms=7.5 if n == 0 else 6.5,
                    color=color,
                    markeredgecolor="white",
                    zorder=4,
                )
            fig.text(
                0.702 + 0.08 * n,
                yy,
                f"{r[axis + '_tested']}/{r['paths']}",
                color=INK,
                fontsize=10,
                ha="center",
                va="center",
            )
        a, b = f"{r['gain']:.2e}".split("e")
        fig.text(
            0.905,
            yy,
            "$" + rf"{a}\times10^{{{int(b)}}}$",
            fontsize=11,
            color=INK,
            ha="center",
            va="center",
        )
    ax.set_facecolor("none")
    fig.text(
        0.037,
        0.072,
        "Counts show paths with at least one comparison. Convergence requires three consecutive steps below 1% on both grids.",
        fontsize=10,
        color=MUTED,
    )
    fig.text(
        0.037,
        0.036,
        "Q is the highest expected fusion energy divided by positive drive work on the largest nuclear basis and latest grids. Break-even is 1.",
        fontsize=10,
        color=MUTED,
    )
    fig.savefig(root / "grids.png", dpi=165)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    render(parser.parse_args().root)
