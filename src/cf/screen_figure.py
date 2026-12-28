"""Comparison of crystal-specific screening and energy gains from archived runs."""

import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .screening import highest_resolution


def _table(path):
    with path.open(encoding="utf8", newline="") as stream:
        return highest_resolution(list(csv.DictReader(stream)))


def render(directory):
    root = Path(directory)
    response = {r["material"]: r for r in _table(root / "response.csv") if float(r["strain"]) == 0}
    trials = _table(root / "driven.csv")
    methods = ("bulk", "periodic_ldos", "lindhard")
    maxima = {
        (m, k): max(
            float(r["log10_gain"]) for r in trials if r["material"] == m and r["method"] == k
        )
        for m in response
        for k in methods
    }
    names = sorted(response, key=lambda m: -maxima[m, "bulk"])
    labels = {
        "PdD075": "PdD₀.₇₅",
        "PdD": "PdD",
        "TiD2": "TiD₂ · cubic",
        "TiD2_tet": "TiD₂ · tetragonal",
        "ZrD2": "ZrD₂",
        "YD2": "YD₂",
        "ZrD15": "ZrD₁.₅",
        **{f"TiD2_v2_{i}": f"TiD₁.₅ · order {i}" for i in (1, 2, 3)},
    }
    ink = "#163346"
    muted = "#486173"
    colors = ["#006BB2", "#C34E19", "#007B67"]
    sizes = [60, 57, 52]
    markers = ["o", "s", "D"]
    y = np.arange(len(names))
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": muted,
            "ytick.color": ink,
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
        }
    ):
        fig = Figure(figsize=(13.5, 7.8), facecolor="white")
        fig.text(
            0.045, 0.916, "How electronic screening changes the search", size=21, weight="bold"
        )
        fig.text(
            0.045,
            0.856,
            "Finest available mesh per cell   /   Three strains   /   300 K",
            size=12,
            color=muted,
        )
        ax = fig.add_axes([0.165, 0.205, 0.292, 0.50])
        bx = fig.add_axes([0.527, 0.205, 0.423, 0.50])
        fig.text(0.045, 0.765, "Screening length at zero strain", size=14, weight="bold")
        fig.text(0.527, 0.765, "Best energy gain across strains and phases", size=14, weight="bold")
        for panel in (ax, bx):
            panel.set_yticks(y)
            panel.set_ylim(len(names) - 0.5, -0.5)
            panel.tick_params(length=0, pad=7)
            panel.set_axisbelow(True)
            panel.grid(axis="x", color="#D6E1E8", linewidth=0.8)
            for yi in y[::2]:
                panel.axhspan(yi - 0.5, yi + 0.5, color="#F2F6F9", lw=0, zorder=0)
        ax.set_yticklabels([labels.get(m, m) for m in names])
        bx.set_yticklabels([])
        for yi, m in enumerate(names):
            ax.plot(
                [float(response[m][k]) for k in ("bulk_a", "localfield_a")],
                [yi, yi],
                color="#9CAEBA",
                lw=1.5,
            )
            vals = [maxima[m, k] for k in methods]
            bx.plot([min(vals), max(vals)], [yi, yi], color="#9CAEBA", lw=1.5)
        for i, k in enumerate(methods):
            opts = dict(
                s=sizes[i],
                marker=markers[i],
                color=colors[i],
                edgecolors="white",
                linewidths=0.65,
                zorder=5,
            )
            bx.scatter([maxima[m, k] for m in names], y + (0.18 * (i - 1)), **opts)
            if i < 2:
                ax.scatter(
                    [float(response[m][("bulk_a", "localfield_a")[i]]) for m in names], y, **opts
                )
        bx.axvline(0, color=ink, lw=1.4, ls="--")
        bx.set_xlim(min(maxima.values()) - 6, max(6, max(maxima.values()) + 4))
        bx.text(0, 1.025, "Parity", ha="center", size=10, transform=bx.get_xaxis_transform())
        ax.set_xlabel("Effective length (Å)", labelpad=10)
        bx.set_xlabel("log₁₀ (fusion energy / positive drive work)", labelpad=10)
        legend = [
            Line2D([], [], color=color, marker=marker, linestyle="none", markersize=7)
            for color, marker in zip(colors, markers)
        ]
        fig.legend(
            legend,
            ["Bulk DOS", "Periodic local DOS", "Lindhard response"],
            loc="upper right",
            bbox_to_anchor=(0.966, 0.886),
            ncols=3,
            frameon=False,
            handletextpad=0.35,
            columnspacing=1.0,
            fontsize=10,
        )
        fig.add_artist(
            Line2D([0.045, 0.955], [0.115, 0.115], transform=fig.transFigure, color="#CDD9E1", lw=1)
        )
        fig.text(
            0.045,
            0.068,
            "Lindhard uses the bulk length with weaker response at short wavelengths. Each marker on the right represents the best of 12 cases.",
            color=muted,
            size=10,
        )
        fig.text(
            0.045,
            0.03,
            "The electronic calculation determines the long-wavelength response. The short-distance interaction remains approximate.",
            color=muted,
            size=10,
        )
        out = root / "comparison.png"
        fig.savefig(out, dpi=155)
        return out
