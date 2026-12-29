"""Plot sensitivity to the direct interior basis, matching radius and quadrature."""

import argparse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .inner_figure import NAMES, _power, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE
from .resolved_compare import LIMIT_PCT, WINDOW

FAMILIES = {
    "deuteron": "Deuteron widths",
    "trimers": "Trimer width pairs",
    "compact": "Compact functions",
    "closed": "Closed-channel widths",
    "open": "Open-channel widths",
    "join": "Matching radius",
    "coulomb": "Coulomb quadrature nodes",
}
STYLES = (
    ("Events", BLUE, "o", 0.756),
    ("Driven", "#75509D", "s", 0.858),
    ("Thermal", ORANGE, "D", 0.964),
)


@dataclass(frozen=True)
class Scan:
    series: str
    size: int
    tested: int
    changes: tuple[float, float, float]

    @property
    def label(self):
        family, _, variant = self.series.removesuffix("_small").partition("_")
        title = FAMILIES.get(family, family.capitalize())
        basis = "small basis" if self.series.endswith("_small") else "large basis"
        if self.series == "join_joint":
            return "Radius · 18 open widths, joint basis"
        if family == "join" and (not variant or variant.isdecimal()):
            return f"Radius · {variant or '16'} open widths, {basis}"
        if family in ("open", "closed") and not variant:
            return f"{title} · {basis}"
        if self.series.endswith("_small"):
            variant = f"{variant} small basis".strip()
        return title + (" · " + variant.replace("_", " ") if variant else "")


def maxima(source):
    """Match the final case within each scan, even when several end at primary."""
    source = Path(source)
    thermal = defaultdict(list)
    for row in _read(source / "expanded/thermal_steps.csv"):
        thermal[row["series"], row["case"]].append(row)
    scans = {}
    for row in _read(source / "stability.csv"):
        name = row["series"]
        size, tested = int(row["size"]), int(row["tested"])
        group = thermal[name, row["final"]]
        if (
            row["model"] != "expanded"
            or not name
            or name in scans
            or int(row["settings"]) != 180
            or tested != min(int(row["increases"]), WINDOW)
            or tested < 1
            or len(group) != len(NAMES)
            or {r["material"] for r in group} != NAMES.keys()
            or sum(int(r["settings"]) for r in group) != 90
            or any(int(r["tested"]) != tested or int(r["size"]) != size for r in group)
        ):
            raise ValueError(f"incomplete or inconsistent comparison for {name}")
        events, driven = float(row["max_events_change_pct"]), float(row["max_change_pct"])
        windows = [float(r["window_max_change_pct"]) for r in group]
        values = np.array([events, driven, *windows])
        if not np.isfinite(values).all() or values.min() < 0 or events > driven:
            raise ValueError(f"invalid changes for {name}")
        scans[name] = Scan(name, size, tested, (events, driven, max(windows)))

    if {name for name, _ in thermal} != scans.keys():
        raise ValueError("thermal and driven scans differ")
    order = {k: i for i, k in enumerate(FAMILIES)}

    def sort_key(scan):
        name = scan.series
        family = order.get(name.partition("_")[0], len(order))
        return family, name.endswith("_small"), name.removesuffix("_small")

    return sorted(scans.values(), key=sort_key)


def _percent(value):
    if value == 0:
        return "0%"
    if value < 0.001 or value >= 1e3:
        mantissa, exponent = f"{value:.2e}".split("e")
        return f"{mantissa}×{_power(int(exponent))}%"
    if 0.9995 <= value < LIMIT_PCT:
        return "<1%"
    return f"{value:.3g}%"


def render(source, out):
    scans = maxima(source)
    values = np.array([s.changes for s in scans])
    short = any(s.tested < WINDOW for s in scans)
    notes = [
        "Driven tests track reaction counts at fixed pulse duration, total energy gain and its two spin contributions across 180 settings.",
        "Thermal tests cover total, branch and partial rates for ten crystal structures at 100 K and 300 K.",
        "The matching radius sets where the interior solution joins the exterior waves. Width counts apply to each open channel in these scans.",
    ]
    if short:
        notes.append(
            "* Fewer than three steps were available. These scans cannot establish stability."
        )
    if (values == 0).any():
        notes.append("Zero changes at the stored precision appear only in the table.")

    top, bottom = 1.66, 0.62 + 0.23 * len(notes)
    panel = 0.57 * len(scans)
    height = top + panel + bottom
    fig = Figure(figsize=(14.2, height), facecolor="white")

    def text(x, y, label, color=INK, size=11, weight="normal", **kwargs):
        fig.text(x, y / height, label, va="center", color=color, size=size, weight=weight, **kwargs)

    text(
        0.036,
        height - 0.412,
        "How the nuclear basis changes D–D reaction rates",
        size=20,
        weight="bold",
    )
    text(
        0.036,
        height - 0.840,
        "Largest absolute percentage change over the last three steps of each scan. "
        "The shaded region marks changes below the 1% target.",
        MUTED,
        11.4,
    )
    header = height - top + 0.23
    text(0.036, header, "Parameter varied", weight="bold")
    text(0.297, header, "Final value", weight="bold", ha="right")
    text(0.330, header, "Largest change on a log scale", weight="bold")
    for label, color, marker, x in STYLES:
        text(x, header, label, color, weight="bold", ha="right")
        fig.add_artist(
            Line2D(
                [x - (0.061 if label == "Thermal" else 0.052)],
                [header / height],
                transform=fig.transFigure,
                color=color,
                marker=marker,
                ms=7,
            )
        )

    ax = fig.add_axes([0.330, bottom / height, 0.330, panel / height])
    ax.set_xscale("log")
    lo = np.log10(values[values > 0].min(initial=0.1))
    hi = np.log10(values.max(initial=10))
    pad = 0.045 * (hi - lo)
    lo, hi = lo - pad, hi + pad
    ax.set_xlim(10**lo, 10**hi)
    stride = int(np.ceil((hi - lo) / 7))
    powers = [k for k in range(int(lo), int(hi) + 1) if k % stride == 0]
    ax.set_xticks(
        [10.0**k for k in powers],
        [f"{10.0**k:g}%" if -2 <= k <= 2 else f"{_power(k)}%" for k in powers],
    )
    ax.set_ylim(len(scans) - 0.5, -0.5)
    ax.set_yticks([])
    ax.tick_params(which="both", length=0, pad=8, colors=MUTED, labelsize=10.3)
    ax.spines[:].set_visible(False)
    ax.axvspan(ax.get_xlim()[0], 1, color="#EDF7F3")
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.axvline(1, color=GREEN, lw=1.6)
    for i, scan in enumerate(scans):
        y = height - top - (i + 0.5) * panel / len(scans)
        text(0.036, y, scan.label + (" *" if scan.tested < WINDOW else ""), size=10.7)
        unit = " fm" if scan.series.partition("_")[0] == "join" else ""
        text(0.297, y, f"{scan.size}{unit}", MUTED, ha="right")
        for j, ((_, color, marker, x), value) in enumerate(zip(STYLES, scan.changes, strict=True)):
            if value > 0:
                ax.plot(
                    value,
                    i + 0.22 * (j - 1),
                    marker,
                    color=color,
                    ms=7.6,
                    mec="white",
                    mew=0.8,
                    zorder=3,
                )
            text(x, y, _percent(value), color, size=10.7, weight="bold", ha="right")
        if i:
            fig.add_artist(
                Line2D(
                    [0.036, 0.964],
                    [(height - top - i * panel / len(scans)) / height] * 2,
                    transform=fig.transFigure,
                    color=GRID,
                    lw=0.55,
                )
            )
    for i, note in enumerate(notes):
        text(0.036, bottom - 0.62 - i * 0.23, note, MUTED, 10.2)
    fig.savefig(out, dpi=160)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path("results/interior"))
    folder = parser.parse_args().source
    render(folder, folder / "convergence.png")
