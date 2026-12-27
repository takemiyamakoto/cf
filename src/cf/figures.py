"""Headless overview of the thermal and two-pulse model sweeps."""

import csv
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

_INK = "#142F43"
_MUTED = "#425C71"
_LINE = "#D4E0E7"
_BLUE, _ORANGE, _TEAL = "#1768A6", "#C35516", "#007D73"


def _read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return [
            {k: v if k == "material" else float(v) if v else None for k, v in row.items()}
            for row in csv.DictReader(f)
        ]


def _gain_panel(fig, rows):
    # Maximize separately for each screening length. Each marker may therefore
    # represent a different strain, phase or coupling.
    maxima = {}
    for row in rows:
        key = row["material"], row["screening_a"]
        maxima[key] = max(maxima.get(key, -np.inf), row["log10_gain"])
    screens = sorted({s for _, s in maxima})
    materials = sorted(
        {m for m, _ in maxima}, key=lambda m: (-max(maxima[m, s] for s in screens), m)
    )
    ax = fig.add_axes((0.136, 0.235, 0.428, 0.453))
    y = np.arange(len(materials))
    for i in y[::2]:
        ax.axhspan(i - 0.5, i + 0.5, color="#F2F6F9", lw=0, zorder=0)
    for j, s in enumerate(screens):
        ax.scatter(
            [maxima[m, s] for m in materials],
            y,
            label=f"{s:g} Å",
            marker="osD^PvX"[j % 7],
            s=64,
            color=(_BLUE, _ORANGE, _TEAL, "#7355A4")[j % 4],
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )
    ax.set_yticks(y, materials)
    ax.set_ylim(len(y) - 0.5, -0.5)
    low = min(min(maxima.values()), 0.0)
    high = max(max(maxima.values()), 0.0)
    pad = 0.055 * (high - low or 1)
    ax.set_xlim(low - pad, high + pad)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=6))
    ax.grid(axis="x", color=_LINE, lw=0.75)
    ax.axvline(0, color=_INK, lw=1.3, ls="--")
    ax.text(0, 1.03, "Parity", ha="center", transform=ax.get_xaxis_transform(), fontsize=10)
    ax.set_xlabel(r"$\log_{10}$ (fusion energy / input energy)", labelpad=8)
    ax.legend(
        ncol=len(screens),
        loc="lower left",
        bbox_to_anchor=(0, 1.007),
        frameon=False,
        borderaxespad=0,
        handletextpad=0.2,
        columnspacing=1,
    )


def _phase_panel(fig, rows, best):
    # Compare identical drive and structure parameters. No envelope over phase.
    controls = ("material", "strain", "screening_a", "temperature_k", "coupling")
    subset = [r for r in rows if all(r[k] == best[k] for k in controls)]
    subset.sort(key=lambda r: r["phase_deg"])
    x = np.arange(len(subset))
    labels = [f"{r['phase_deg']:g}°" for r in subset]
    fig.text(
        0.652,
        0.746,
        f"{best['material']}   ·   strain {100 * best['strain']:g}%   ·   "
        f"{best['screening_a']:g} Å   ·   coupling {best['coupling']:g}",
        color=_MUTED,
    )
    for y, values, caption, color, fmt in (
        (
            0.51,
            [10.0 ** r["log10_rate_boost"] for r in subset],
            "Yield / thermal yield",
            _BLUE,
            ".4g",
        ),
        (
            0.235,
            [100 * (r["interference_factor"] - 1) for r in subset],
            "Yield vs. dephased control, same populations (Δ%)",
            _TEAL,
            "+.3g",
        ),
    ):
        ax = fig.add_axes((0.692, y, 0.267, 0.154))
        fig.text(0.652, y + 0.176, caption, weight="bold", fontsize=10)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=_LINE, lw=0.75)
        ax.axhline(0, lw=1, color=_MUTED)
        ax.bar(x, values, width=0.48, color=color)
        ax.set_xlim(-0.62, len(x) - 0.38)
        ax.set_xticks(x, labels)
        ax.margins(y=0.25)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        for i, v in enumerate(values):
            ax.annotate(
                format(v, fmt),
                (i, v),
                xytext=(0, 3 if v >= 0 else -3),
                textcoords="offset points",
                ha="center",
                va="bottom" if v >= 0 else "top",
                fontsize=9.5,
                weight="bold",
            )
    ax.set_xlabel("Second-pulse phase", labelpad=8)


def overview(directory: Path) -> Path:
    """Render a completed scan from its persisted outputs, without rerunning the model."""
    directory = Path(directory)
    summary = json.loads((directory / "summary.json").read_text(encoding="utf-8"))
    driven = _read(directory / "driven.csv")
    thermal = _read(directory / "thermal.csv")
    best = summary["best_model_gain"]
    gain = best["log10_gain"]
    peak = max(thermal, key=lambda r: r["log10_power_w_cm3"])
    target = directory / "overview.png"
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": _INK,
            "axes.labelcolor": _INK,
            "axes.spines.top": False,
            "axes.spines.bottom": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
            "xtick.color": _MUTED,
            "ytick.color": _MUTED,
            "xtick.major.size": 0,
            "ytick.major.size": 0,
            "xtick.major.pad": 7,
            "ytick.major.pad": 6,
        }
    ):
        fig = Figure(figsize=(13.5, 7.6), facecolor="white")
        fig.text(0.04, 0.913, "Deuterium in crystals", fontsize=23, weight="bold")
        fig.text(
            0.04,
            0.86,
            f"Two-pulse pair model   /   {best['temperature_k']:g} K   /   "
            f"{summary['n_structures']} structures   /   {len(driven)} drive cases",
            color=_MUTED,
            fontsize=12,
        )
        side = "below" if gain < 0 else "above"
        gap = f"{abs(gain):.1f} orders of magnitude {side} parity" if gain else "At parity"
        fig.text(0.96, 0.92, gap, ha="right", fontsize=16, weight="bold", color=_BLUE)
        fig.text(0.96, 0.86, "Best modeled energy gain across the scan", ha="right", color=_MUTED)
        for x, title in (
            (0.04, "A    Best gain by screening length"),
            (0.652, "B    Phase scan at the best setting"),
        ):
            fig.text(x, 0.79, title, weight="bold", fontsize=14)
        fig.text(
            0.04,
            0.746,
            f"Peak log₁₀(gain) = {gain:.1f}   ·   "
            f"{best['material']} at {best['phase_deg']:g}° and {best['screening_a']:g} Å",
            color=_MUTED,
        )
        _gain_panel(fig, driven)
        _phase_panel(fig, driven, best)
        for y in (0.83, 0.115):
            fig.add_artist(Line2D([0.04, 0.96], [y, y], transform=fig.transFigure, color=_LINE))
        fig.text(
            0.04,
            0.071,
            "Thermal reference    "
            f"Peak log₁₀(power density in W/cm³) = {peak['log10_power_w_cm3']:.1f}   ·   "
            f"{peak['material']} at {peak['temperature_k']:g} K and {peak['screening_a']:g} Å",
        )
        fig.text(
            0.04,
            0.031,
            "Reduced model only. Each point in A maximizes over strain, phase and "
            "coupling. The scan does not establish stability, measured yield or net electricity.",
            color=_MUTED,
            fontsize=10,
        )
        fig.savefig(target, dpi=180, facecolor="white")
    return target
