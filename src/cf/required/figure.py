"""Required distance against screening length, drawn from the saved tables."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullLocator

from ..crystals import shells
from ..hydrides import load
from ..path_figure import GRID, INK, MUTED
from .study import SHORTEST_HYDRIDE_A

# One blue ramp for the ordered quanta and a separate hue for the shrinking bond.
SERIES = (
    ("37.0", "37 meV", "#84B9F3", "o"),
    ("100.0", "100 meV", "#338CED", "s"),
    ("500.0", "500 meV", "#1B64BE", "D"),
    ("10000.0", "10,000 meV", "#0E3D7E", "^"),
    ("bond", "stiffens as a shrinking D₂ bond would", "#F47230", "v"),
)
PANELS = (
    ("power", "1 W/cm³ with no drive"),
    ("drive", "The drive repays its own work"),
)
LEFT, RIGHT = 0.0042, 0.95  # drawn positions of "no repulsion" and "no screening"


def _read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def _place(length: float) -> float:
    if length == 0:
        return LEFT
    return RIGHT if math.isinf(length) else length


def _panel(ax, rows, criterion, title, summary, pairs):
    archive = summary["archive"]
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.0031, 1.3)
    ax.set_ylim(0.0024, 5.5)
    low, high = summary["computed_screening_min_a"], summary["computed_screening_max_a"]
    ax.axvspan(low, high, color="#EDF1F4", lw=0, zorder=0)
    ax.axhspan(archive["shortest_a"], archive["longest_a"], color="#C9D5DD", lw=0, zorder=1)
    for y in pairs:
        ax.axhline(y, color=MUTED, lw=1.3, ls=(0, (5, 3.4)), zorder=1)
    for key, _, color, marker in SERIES:
        found = {
            float(r["screening_a"]): r
            for r in rows
            if r["quantum_mev"] == key and r["criterion"] == criterion and r["distance_a"]
        }
        points = sorted((_place(x), float(r["distance_a"]), r["scope"]) for x, r in found.items())
        inner = [(x, y) for x, y, _ in points if LEFT < x < RIGHT]
        ax.plot(*zip(*inner), color=color, lw=2, zorder=4) if inner else None
        for x, y, scope in points:
            ax.plot(
                x,
                y,
                marker=marker,
                ms=7.5,
                mec=color if scope == "outside" else "white",
                mfc="white" if scope == "outside" else color,
                mew=1.7 if scope == "outside" else 1.0,
                ls="none",
                zorder=5,
            )
    ax.set_title(title, loc="left", pad=12, fontsize=13.4, fontweight="bold")
    ticks = {LEFT: "no\nrepulsion", 0.01: "0.01", 0.03: "0.03", 0.1: "0.1", 0.3: "0.3"}
    ticks[RIGHT] = "no\nscreening"
    ax.xaxis.set_major_locator(FixedLocator(list(ticks)))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels(list(ticks.values()))
    marks = (0.003, 0.01, 0.03, 0.1, 0.3, 1, 3)
    ax.yaxis.set_major_locator(FixedLocator(marks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticklabels([f"{y:g}" for y in marks])
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=7)
    ax.set_xlabel("Screening length (Å), stronger screening to the left", labelpad=9)


def render(directory: Path) -> Path:
    root = Path(directory)
    rows = _read(root / "crossings.csv")
    summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
    molecule = next(
        float(r["distance_a"]) for r in _read(root / "materials.csv") if r["name"] == "D2"
    )
    squeezed = min(shells(h.crystal)[0].distance_a for h in load().values())  # at 100 GPa
    style = {
        "font.family": "DejaVu Sans",
        "font.size": 10.8,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
    }
    with mpl.rc_context(style):
        fig = Figure(figsize=(13.2, 8.0), facecolor="white")
        fig.text(0.052, 0.938, "How close a deuteron pair would have to be", size=20, weight="bold")
        fig.text(
            0.052,
            0.897,
            "Pair model at 300 K. Each point is the largest distance that passes. "
            "Points below a line need pairs closer than that material has.",
            size=11.4,
            color=MUTED,
        )
        axes = [fig.add_axes([x, 0.262, 0.36, 0.54]) for x in (0.082, 0.472)]
        for ax, (criterion, title) in zip(axes, PANELS):
            _panel(ax, rows, criterion, title, summary, (SHORTEST_HYDRIDE_A, squeezed, molecule))
        axes[0].set_ylabel("Largest D–D distance that passes (Å)", labelpad=8)
        axes[1].set_yticklabels([])
        archive = summary["archive"]
        low, high = archive["shortest_a"], archive["longest_a"]
        names = (
            (math.sqrt(low * high), f"Main crystals, {low:.2f}–{high:.2f} Å"),
            (SHORTEST_HYDRIDE_A, f"Closest hydride, {SHORTEST_HYDRIDE_A:.2f} Å"),
            (squeezed, f"At 100 GPa, {squeezed:.2f} Å"),
            (molecule, f"D₂ molecule, {molecule:.2f} Å"),
        )
        for y, name in names:
            axes[1].annotate(
                name,
                (1, y),
                xycoords=("axes fraction", "data"),
                xytext=(9, 0),
                textcoords="offset points",
                va="center",
                size=9.6,
                color=INK,
            )
        low, high = summary["computed_screening_min_a"], summary["computed_screening_max_a"]
        axes[0].text(
            math.sqrt(low * high),
            0.0029,
            "computed for\nthese crystals",
            ha="center",
            size=9.2,
            color=MUTED,
        )
        axes[0].text(0.066, 0.103, "0.07–0.08 Å for every vibration", size=9.8, color=INK)
        axes[1].text(0.0088, 0.0137, "0.006–0.011 Å with any repulsion left", size=9.8, color=INK)
        handles = [
            Line2D([], [], color=c, marker=m, lw=2, ms=7.5, mec="white", label=label)
            for _, label, c, m in SERIES
        ]
        fig.legend(
            handles=handles,
            loc="lower left",
            bbox_to_anchor=(0.045, 0.064),
            ncol=5,
            frameon=False,
            handletextpad=0.6,
            columnspacing=1.9,
        )
        fig.text(0.052, 0.124, "Vibration energy of the pair", size=10.8, weight="bold")
        fig.text(
            0.052,
            0.035,
            "Hollow points: the pair no longer vibrates at the stated energy, so the model has left "
            "its range and the point is not a prediction.",
            size=10.2,
            color=MUTED,
        )
        path = root / "required.png"
        fig.savefig(path, dpi=170, metadata={"Software": None})
    return path


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?", default=Path("results/required"))
    print(render(parser.parse_args(argv).directory))


if __name__ == "__main__":
    main()
