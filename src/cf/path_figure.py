"""Render the displacement response and energy balance from the public tables."""

import csv
import json
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D

from .nonlinear import C, Surface

INK = "#123349"
MUTED = "#4B6475"
BLUE = "#0766A5"
ORANGE = "#B74A12"
GREEN = "#007664"
GRID = "#DCE5EC"


def _chart(title, subtitle, height=6.35):
    fig = Figure(figsize=(13.2, height), facecolor="white")
    fig.text(0.048, 0.912, title, color=INK, weight="bold", fontsize=20)
    fig.text(0.048, 0.846, subtitle, color=MUTED, fontsize=11.7)
    return fig


def _response(source, out):
    base = source / "paths" / "TiD2_+0.0000_4-5"
    surface = Surface(json.loads((base / "surface.json").read_text()))
    data = json.loads((base / "charge.json").read_text())
    rr = data["points"][:-2]
    r = np.array([row["distance_a"] for row in rr])
    phi = np.array([row["sphere_redistributed_e"] for row in rr])
    lin = phi - np.array([row["sphere_nonlinear_e"] for row in rr])
    x = np.linspace(surface.reference, 0.2, 500)
    v = C * (1 / x - 1 / surface.reference)
    sel = int(np.argmin(abs(r - 1.1)))
    fig = _chart(
        "Electrons accumulate between the approaching deuterons",
        "Cubic TiD₂    /    zero strain    /    fixed midpoint    /    11 self-consistent electronic solutions",
    )
    a = fig.add_axes([0.085, 0.236, 0.376, 0.475])
    b = fig.add_axes([0.575, 0.236, 0.376, 0.475])
    for ax in (a, b):
        ax.set_xlim(2.28, 0.15)
        ax.set_xticks([2.2, 1.8, 1.4, 1.1, 0.8, 0.5, 0.2])
        ax.axvline(1.1, color="#9AB1C1", ls=":", lw=1.3, zorder=1)
        ax.grid(axis="y", color=GRID, lw=0.85)
        ax.set_xlabel("D–D separation (Å)", labelpad=8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0, pad=7)
        ax.axhline(0, color=MUTED, lw=0.65)
    for ax, title in [
        (a, "Extra electrons near the midpoint"),
        (b, "Work to bring the pair together (eV)"),
    ]:
        ax.set_title(title, loc="left", pad=14, fontweight="bold", fontsize=13.4)
    a.plot(
        r, phi, marker="o", color=GREEN, lw=2.3, markersize=5.5, label="Self-consistent response"
    )
    a.plot(r, lin, color=ORANGE, lw=2, ls="--", label="Linear extrapolation")
    a.set_ylim(-0.012, 0.55)
    a.annotate(
        f"{phi[sel]:.3f}",
        (r[sel], phi[sel]),
        xytext=(-49, 12),
        textcoords="offset points",
        color=GREEN,
        weight="bold",
    )
    a.annotate(
        f"{lin[sel]:.3f}",
        (r[sel], lin[sel]),
        xytext=(23, 8),
        textcoords="offset points",
        color=ORANGE,
        weight="bold",
    )
    b.plot(x, surface(x), color=BLUE, lw=2.3, label="Crystal energy change")
    b.scatter(r, surface(r), s=29, color=BLUE, zorder=3)
    b.plot(x, v, color=ORANGE, lw=2, ls="--", label="Bare D–D repulsion alone")
    b.set_ylim(-1.4, 71)
    for ax in (a, b):
        ax.legend(loc="upper left", frameon=False, fontsize=10.2)
    b.annotate(
        f"{surface(1.1):.2f} eV",
        (1.1, surface(1.1)),
        xytext=(-65, 25),
        textcoords="offset points",
        color=BLUE,
        weight="bold",
        arrowprops=dict(arrowstyle="-", color=BLUE),
    )
    b.annotate(
        f"{surface(0.2):.1f} eV",
        (0.2, surface(0.2)),
        xytext=(-83, 4),
        textcoords="offset points",
        color=BLUE,
        weight="bold",
    )
    fig.text(
        0.048,
        0.070,
        "Left   •   Change in a sphere of radius 0.50 Å after subtracting the densities of the moving isolated atoms.",
        color=MUTED,
        fontsize=10.5,
    )
    fig.text(
        0.048,
        0.029,
        "Right   •   Energies relative to 2.22 Å. The crystal calculation includes the electrons, host and periodically repeated ions.",
        color=MUTED,
        fontsize=10.5,
    )
    fig.savefig(out / "approach.png", dpi=155)


def _gains(out):
    with (out / "leaders.csv").open(newline="", encoding="utf8") as f:
        leaders = list(csv.DictReader(f))
    with (out / "driven.csv").open(newline="", encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    names = {
        "TiD2": "Cubic TiD₂",
        "TiD2_tet": "Tetragonal TiD₂",
        "PdD": "PdD",
        "PdD075": "PdD₀.₇₅",
        "ZrD2": "ZrD₂",
        "ZrD15": "ZrD₁.₅",
        "YD2": "YD₂",
        **{f"TiD2_v2_{i}": f"TiD₁.₅ · order {i}" for i in (1, 2, 3)},
    }
    fig = _chart(
        "Energy returned by fusion for each unit of drive work",
        "Best direct result per crystal at 300 K    /    finest sampled electronic grid for each pair and strain",
        height=7.65,
    )
    ax = fig.add_axes([0.209, 0.227, 0.575, 0.499])
    y = np.arange(len(leaders))
    ax.set_ylim(len(y) - 0.5, -0.5)
    ax.set_yticks(y, labels=[names[d["material"]] for d in leaders])
    ax.tick_params(length=0, pad=8)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=GRID, linewidth=0.9)
    for k, d in enumerate(leaders):
        if k % 2 == 0:
            ax.axhspan(k - 0.5, k + 0.5, color="#F1F6F9", zorder=-1)
        match = [
            r
            for r in rows
            if all(r[key] == d[key] for key in ("material", "bond", "strain", "mesh", "phase_deg"))
        ]
        values = [float(r["log10_gain"]) for r in match]
        gain = float(d["log10_gain"])
        ax.plot([min(values), max(values)], [k, k], color=GREEN, lw=4, solid_capstyle="round")
        ax.scatter(gain, k, color=BLUE, s=69, zorder=3, edgecolors="white", linewidth=1)
        ax.text(
            1.035,
            k,
            f"{gain:.2f}",
            transform=ax.get_yaxis_transform(),
            va="center",
            color=INK,
            weight="bold",
            size=11,
        )
        ax.text(
            1.186,
            k,
            f"{float(d['strain']):+.0%}",
            transform=ax.get_yaxis_transform(),
            va="center",
            color=INK,
            size=11,
        )
    ax.set_xlim(min(-122, min(float(d["log10_gain"]) for d in leaders) - 7), 5)
    ax.set_xlabel("log₁₀ (primary fusion energy / positive drive work)", labelpad=10)
    ax.axvline(0, color=ORANGE, ls="--", lw=1.4)
    ax.text(
        0,
        1.045,
        "Parity",
        ha="center",
        transform=ax.get_xaxis_transform(),
        color=ORANGE,
        weight="bold",
    )
    for x, t in [(1.035, "log₁₀ Q"), (1.186, "Strain")]:
        ax.text(x, 1.045, t, transform=ax.transAxes, weight="bold", color=INK)
    fig.legend(
        handles=[
            Line2D(
                [0], [0], lw=0, marker="o", color=BLUE, markersize=8, label="Direct energy curve"
            ),
            Line2D([0], [0], lw=4, color=GREEN, label="Range across curve variations"),
        ],
        bbox_to_anchor=(0.042, 0.818),
        loc="upper left",
        ncol=2,
        frameon=False,
    )
    fig.text(
        0.048,
        0.082,
        "Each range keeps the pair, strain, phase and electronic mesh fixed. It tests the short-range and outer extrapolations",
        color=MUTED,
        fontsize=10.5,
    )
    fig.text(
        0.048,
        0.046,
        "and a molecular correction. The ranges omit electronic grid, periodic image and model uncertainty.",
        color=MUTED,
        fontsize=10.5,
    )
    fig.savefig(out / "gains.png", dpi=155)


def render(source, directory):
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": INK,
            "font.size": 11,
            **{f"axes.spines.{side}": False for side in ("top", "bottom", "left", "right")},
        }
    ):
        _response(Path(source), Path(directory))
        _gains(Path(directory))
