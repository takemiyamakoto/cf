"""Rates and rank ranges of the catalog and additional crystals from saved tables."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

INK, MUTED, GRID, BAND = "#163346", "#486173", "#D6E1E8", "#F2F6F9"
GROUPS = {
    "catalog": ("#006BB2", "o", "Original seven"),
    "ambient": ("#C34E19", "s", "Added, low pressure"),
    "pressure": ("#00805F", "D", "Added, 100 to 173 GPa"),
}
SUBSCRIPT = str.maketrans("0123456789.", "₀₁₂₃₄₅₆₇₈₉.")
LABELS = {
    "PdD075": "PdD₀.₇₅",
    "TiD2": "TiD₂ · cubic",
    "TiD2_tet": "TiD₂ · tetragonal",
    "ZrD15": "ZrD₁.₅",
    "AlD3": "AlD₃ · alpha",
    "AlD3_109GPa": "AlD₃ · cubic",
    "LaNiInD": "LaNiInD₁.₃₃",
    "CeNiInD": "CeNiInD₁.₃₃",
    "NdNiInD": "NdNiInD₁.₃₃",
}


def _table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def render(directory):
    root = Path(directory)
    crystals = {r["crystal"]: r for r in _table(root / "structures.csv")}
    spread = {
        r["crystal"]: r
        for r in _table(root / "stability.csv")
        if r["scenario"] == "separate" and r["measure"] == "log10_pair_s"
    }
    refined = {
        r["crystal"]: float(r["refined_log10_s"]) for r in _table(root / "refined_match.csv")
    }
    (molecule,) = _table(root / "molecule.csv")
    names = sorted(crystals, key=lambda n: -float(spread[n]["median_log10"]))
    style = {
        "font.family": "DejaVu Sans",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": INK,
        "font.size": 11,
        **{f"axes.spines.{s}": False for s in ("top", "right", "bottom", "left")},
    }
    with mpl.rc_context(style):
        fig = Figure(figsize=(13.5, 12.2), facecolor="white")
        fig.text(
            0.04, 0.955, "Close pairs lead, most other ranks are unsettled", size=21, weight="bold"
        )
        fig.text(
            0.04,
            0.926,
            "Undriven closest pair at 300 K   /   Unknown screening length and vibrational energy",
            size=12,
            color=MUTED,
        )
        ax = fig.add_axes([0.165, 0.125, 0.45, 0.72])
        bx = fig.add_axes([0.665, 0.125, 0.295, 0.72])
        fig.text(0.165, 0.888, "Fusion rate per pair", size=14, weight="bold")
        fig.text(0.665, 0.888, "Rank among 27", size=14, weight="bold")
        for panel in (ax, bx):
            panel.set_ylim(len(names) - 0.5, -0.5)
            panel.set_yticks(range(len(names)))
            panel.tick_params(length=0, pad=7)
            panel.set_axisbelow(True)
            panel.grid(axis="x", color=GRID, linewidth=0.8)
            for y in range(0, len(names), 2):
                panel.axhspan(y - 0.5, y + 0.5, color=BAND, lw=0, zorder=0)
        ax.set_yticklabels([LABELS.get(n, n.translate(SUBSCRIPT)) for n in names])
        bx.set_yticklabels([])
        for y, name in enumerate(names):
            r, s = crystals[name], spread[name]
            color, marker, _ = GROUPS[r["group"]]
            dot = dict(color=color, marker=marker, ms=8.5, mec="white", mew=1.5, ls="none")
            line = dict(color=color, lw=2, solid_capstyle="round", zorder=2)
            ax.plot([float(r["pair_lowest"]), float(r["pair_highest"])], [y, y], **line)
            ax.plot(float(r["pair_0.4"]), y, zorder=3, **dot)
            if name in refined:
                ax.plot(refined[name], y, marker="|", color=INK, ms=15, mew=2.5, zorder=4)
            bx.plot([int(s["rank_low"]), int(s["rank_high"])], [y, y], **line)
            bx.plot(float(s["rank_median"]), y, zorder=3, **dot)
        free = float(molecule["molecule_log10_s"])
        ax.axvline(free, color=MUTED, lw=1.5, ls=(0, (6, 4)), zorder=1)
        ax.annotate(
            f"Free D₂ molecule, {free:.1f}".replace("-", "−"),
            (free, 1),
            xycoords=("data", "axes fraction"),
            xytext=(4, 5),
            textcoords="offset points",
            ha="right",
            size=10,
            color=MUTED,
        )
        ax.set_xlabel("log₁₀ of events per second per pair", labelpad=9)
        bx.set_xlabel("Rank (1 is fastest)", labelpad=9)
        bx.set_xlim(0, 28)
        bx.set_xticks([1, 5, 10, 15, 20, 25])
        handles = [
            Line2D([], [], color=c, marker=m, ms=8.5, mec="white", mew=1.5, lw=2, label=text)
            for c, m, text in GROUPS.values()
        ]
        handles.append(
            Line2D(
                [],
                [],
                color=INK,
                marker="|",
                ms=13,
                mew=2.5,
                ls="none",
                label="Refined calculation",
            )
        )
        fig.legend(
            handles=handles, loc="lower left", bbox_to_anchor=(0.155, 0.042), ncol=4, frameon=False
        )
        fig.text(
            0.165,
            0.022,
            "Left: lines span screening lengths 0.2 to 0.6 Å and the vibrational range. "
            "Dots mark 0.4 Å and the middle energy.\n"
            "Right: 5 to 95% rank range when each crystal has its own unknown screening length. "
            "Dots mark the median.",
            size=10,
            color=MUTED,
            va="center",
        )
        fig.savefig(root / "ranking.png", dpi=160, facecolor="white")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir", type=Path, default=Path("results/hydrides"))
    render(parser.parse_args(argv).dir)


if __name__ == "__main__":
    main()
