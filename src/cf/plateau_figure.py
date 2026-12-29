"""Show the largest step in every D–D product channel across all matching radii and basis scans."""

import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from .inner_figure import NAMES, _power, _read
from .path_figure import GRID, INK, MUTED
from .resolved_compare import LIMIT_PCT, WINDOW
from .tensor_replay import CHANNELS

SCANS = {
    "deuteron": "Deuteron widths",
    "trimers": "Trimer width pairs",
    "open": "Open-channel widths",
    "compact": "Compact functions",
    "closed": "Closed-channel widths",
    "combined": "All basis sizes together",
    "join": "Matching radius",
}
MODES = {"driven": 180, "thermal": 90}
FIELDS = tuple(f"max_{c}_change_pct" for c in CHANNELS)
SHADES = (
    ("#EAF2F6", "Below 0.01%"),
    ("#B0DFD7", "0.01% to below 0.1%"),
    ("#126D69", "0.1% to below 1%"),
    ("#AB4417", "1% or more"),
)


def _values(rows):
    x = np.array([[float(r[k]) for k in FIELDS] for r in rows])
    if not np.isfinite(x).all() or np.any(x < 0):
        raise ValueError("invalid partial rate change")
    return x


def maxima(source):
    """Take the complete sequence, checking its last three steps against the summary."""
    root = Path(source) / "expanded"

    def key(r):
        return (r["series"], r["mode"], r["material"])

    groups = defaultdict(list)
    for row in _read(root / "channel_steps.csv"):
        groups[key(row)].append(row)
    summary = _read(root / "channel_stability.csv")
    index = {key(row): row for row in summary}
    expected = {(s, m, c) for s in SCANS for m in MODES for c in NAMES}
    if len(summary) != len(index) or set(index) != expected or set(groups) != expected:
        raise ValueError("incomplete or duplicated channel scans")
    sizes = {}
    changes = {}
    for series in SCANS:
        all_steps = []
        reference = None
        for mode, total in MODES.items():
            count = 0
            for material in NAMES:
                k = (series, mode, material)
                group = sorted(groups[k], key=lambda r: int(r["size"]))
                s = index[k]
                settings = int(s["settings"])
                count += settings
                starts = [(int(r["prior_size"]), r["prior"]) for r in group]
                ends = [(int(r["size"]), r["case"]) for r in group]
                path = starts[:1] + ends
                if (
                    len(group) != int(s["increases"])
                    or len(group) < WINDOW
                    or int(s["tested"]) != WINDOW
                    or settings <= 0
                    or any(int(r["settings"]) != settings for r in group)
                    or starts[1:] != ends[:-1]
                    or any(a[0] >= b[0] for a, b in zip(starts, ends, strict=True))
                    or (path[0][1], path[-1][1]) != (s["first"], s["final"])
                    or len({name for _, name in path}) != len(path)
                    or (reference is not None and path != reference)
                ):
                    raise ValueError(f"broken sequence for {k}")
                reference = path
                values = _values(group)
                if not np.allclose(
                    values[-WINDOW:].max(axis=0), _values([s])[0], rtol=1e-12, atol=0
                ):
                    raise ValueError(f"step and final window disagree for {k}")
                all_steps.append(values)
            if count != total:
                raise ValueError(f"incomplete {mode} settings for {series}")
        sizes[series] = [i for i, _ in reference]
        changes[series] = np.max(all_steps, axis=0)
    return sizes, changes


def _percent(x):
    if x == 0:
        return "0%"
    if x < 0.001 or x >= 1.0e3:
        a, e = f"{x:.1e}".split("e")
        return f"{a}×{_power(int(e))}%"
    if 0.9995 <= x < LIMIT_PCT:
        return "<1%"
    return f"{x:.3g}%"


def render(source, out):
    sizes, changes = maxima(source)
    matrix = np.stack([changes[name].max(axis=0) for name in SCANS])
    join = changes["join"]
    # Positions are expressed in inches, so an extra radius interval simply
    # adds a row without reducing the font sizes of an existing table.
    width = 13.4
    pitch = 0.515
    height = 4.65 + pitch * (len(matrix) + len(join))
    fig = Figure(figsize=(width, height), facecolor="white")
    left = 0.46
    right = width - left
    x0 = 4.16
    cell = (right - x0) / 6

    def text(x, y, label, size=11, color=INK, bold=False, ha="left"):
        fig.text(
            x / width,
            1 - y / height,
            label,
            va="center",
            ha=ha,
            color=color,
            fontsize=size,
            weight="bold" if bold else "normal",
        )

    def box(x, y, w, h, color):
        fig.add_artist(
            Rectangle(
                (x / width, 1 - (y + h / 2) / height),
                w / width,
                h / height,
                transform=fig.transFigure,
                facecolor=color,
                edgecolor="none",
            )
        )

    def rule(x, y, w):
        fig.add_artist(
            Line2D(
                [x / width, (x + w) / width],
                [1 - y / height] * 2,
                color=GRID,
                linewidth=1.1,
                transform=fig.transFigure,
            )
        )

    text(left, 0.43, "D–D rate stability by reaction channel", 21, bold=True)
    text(
        left,
        0.89,
        "Largest absolute change between adjacent calculations at fixed crystal settings.",
        12,
        MUTED,
    )
    passing = int(np.sum(matrix < LIMIT_PCT))
    text(right, 0.43, f"{passing} of {matrix.size}", 18, bold=True, ha="right")
    text(right, 0.83, "comparisons below 1%", 10.7, MUTED, ha="right")
    for x, (color, label) in zip((left, 3.34, 7.03, 10.55), SHADES, strict=True):
        box(x, 1.39, 0.23, 0.17, color)
        text(x + 0.32, 1.39, label, 10.8)
    rule(left, 1.72, right - left)
    for i, label in enumerate(("¹S₀", "¹D₂", "³D₂")):
        mid = x0 + (2 * i + 1) * cell
        text(mid, 2.03, label, 15, bold=True, ha="center")
        rule(mid - cell + 0.10, 2.25, 2 * cell - 0.20)
    text(left, 2.03, "Outgoing partial wave", 11.2, MUTED)
    text(left, 2.49, "Parameter varied", 11.6, bold=True)
    text(x0 - 0.16, 2.49, "Range", 11.6, bold=True, ha="right")
    for j, name in enumerate(("p + t", "n + ³He") * 3):
        text(x0 + (j + 0.5) * cell, 2.49, name, 11.6, bold=True, ha="center")

    def row(y, name, span, values):
        text(left, y, name, 11.3)
        text(x0 - 0.16, y, span, 11, MUTED, ha="right")
        for j, val in enumerate(values):
            group = int(np.searchsorted((0.01, 0.1, LIMIT_PCT), val, side="right"))
            x = x0 + j * cell
            gap = 0.035 if j % 2 else 0.085
            box(x + gap / 2, y, cell - (0.035 + 0.085) / 2, pitch - 0.038, SHADES[group][0])
            text(
                x + cell / 2, y, _percent(val), 11.4, INK if group < 2 else "white", True, "center"
            )

    y = 2.98
    for name, values in zip(SCANS, matrix, strict=True):
        grid = sizes[name]
        span = f"{grid[0]}–{grid[-1]}" + (" fm" if name == "join" else "")
        row(y, SCANS[name], span, values)
        y += pitch
    text(left, y + 0.06, "Matching radius by step", 12, bold=True)
    rule(x0, y + 0.06, right - x0)
    y += 0.57
    for a, b, values in zip(sizes["join"][:-1], sizes["join"][1:], join, strict=True):
        row(y, f"{a} → {b} fm", "", values)
        y += pitch
    text(
        left,
        y + 0.06,
        "Each cell covers all steps in the indicated range across 10 crystals, 180 driven settings and 90 thermal settings.",
        10.9,
        MUTED,
    )
    text(
        left,
        y + 0.37,
        "The two products in each partial wave are proton plus triton (p + t) and neutron plus helium-3 (n + ³He).",
        10.9,
        MUTED,
    )
    fig.savefig(out, dpi=160)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path("results/plateau"))
    root = parser.parse_args(argv).source
    render(root, root / "convergence.png")


if __name__ == "__main__":
    main()
