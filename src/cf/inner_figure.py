"""Plot the inner potential and paired energy gains from the published tables."""

import argparse
import csv
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from scipy.interpolate import CubicHermiteSpline, PchipInterpolator

from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE

SHADE = "#F0F6F9"
NAMES = {
    "TiD2": "Cubic TiD₂",
    "TiD2_tet": "Tetragonal TiD₂",
    "PdD": "PdD",
    "PdD075": "PdD₀.₇₅",
    "ZrD2": "ZrD₂",
    "ZrD15": "ZrD₁.₅",
    "YD2": "YD₂",
    **{f"TiD2_v2_{i}": f"TiD₁.₅ · order {i}" for i in (1, 2, 3)},
}


def _read(path):
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"no data in {path.name}")
    return rows


def _chart(title, subtitle, height):
    fig = Figure(figsize=(13.2, height), facecolor="white")
    fig.text(0.045, 0.906, title, weight="bold", fontsize=20)
    fig.text(0.045, 0.841, subtitle, color=MUTED, fontsize=11.7)
    return fig


def _profile(rows):
    # 'aligned' includes the 0.25 Å sample that determines the slope at 0.20 Å.
    sample = [r for r in rows if r["material"] == "TiD2" and float(r["strain"]) == 0]
    if not sample:
        raise ValueError("points.csv needs the unstrained cubic TiD2 path")
    mesh = max(int(row["mesh"]) for row in sample)
    sample = sorted((r for r in sample if int(r["mesh"]) == mesh), key=lambda r: float(r["r_a"]))
    radii = np.array([float(r["r_a"]) for r in sample])
    values = np.array([float(r["aligned_finite_ev"]) for r in sample])
    old = np.array([float(r["quadratic_finite_ev"]) for r in sample])
    if not {0, 0.05, 0.1, 0.15, 0.2, 0.25}.issubset(radii) or np.any(np.diff(radii) <= 0):
        raise ValueError("missing or duplicate TiD2 separations")
    join = np.searchsorted(radii, 0.2)
    y = values - values[join]
    # Reproduce the interval interpolant of inner.Surface, including the flat
    # derivative at coalescence. The old polynomial is exact on this interval.
    inner = radii[: join + 1]
    slopes = PchipInterpolator(radii, y, extrapolate=False)(inner, 1)
    slopes[0] = 0
    curve = CubicHermiteSpline(inner, y[: join + 1], slopes, extrapolate=False)
    return inner, curve, old[0] - old[join]


def _potential(rows, out):
    r, curve, endpoint = _profile(rows)
    fig = _chart(
        "Inside the 0.20 Å boundary in cubic TiD₂",
        "Unstrained crystal    /    The two curves share the same energy at 0.20 Å.",
        6.45,
    )

    def previous(x):
        return endpoint * (1 - (x / 0.20) ** 2)

    x = np.linspace(0, 0.20, 601)
    ax = fig.add_axes([0.079, 0.239, 0.427, 0.45])
    ax.set_title("Change in the finite energy (eV)", fontsize=13, loc="left", weight="bold", pad=22)
    ax.set_xlim(0.205, -0.005)
    ax.set_ylim(min(curve(0), endpoint) - 0.65, 0.45)
    ax.set_xticks([0.20, 0.15, 0.10, 0.05, 0])
    ax.set_yticks(np.arange(0, min(endpoint, curve(0)) - 0.65, -2))
    ax.set_xlabel("Deuteron separation (Å)", labelpad=10)
    ax.tick_params(length=0, pad=7)
    ax.grid(axis="y", color=GRID, lw=0.9)
    ax.set_axisbelow(True)
    ax.fill_between(x, curve(x), previous(x), color="#DDEFF2")
    ax.plot(x, previous(x), lw=2.2, ls="--", color=ORANGE)
    ax.plot(x, curve(x), lw=2.3, color=BLUE)
    ax.scatter(r, curve(r), s=36, zorder=3, color=BLUE, edgecolor="white", linewidth=0.9)
    ax.text(0.26, 0.81, "Earlier quadratic", weight="bold", color=ORANGE, transform=ax.transAxes)
    ax.annotate(
        "Calculated points",
        (0.10, curve(0.10)),
        xytext=(-34, -18),
        ha="right",
        va="center",
        weight="bold",
        color=BLUE,
        textcoords="offset points",
        arrowprops=dict(arrowstyle="-", color=BLUE, shrinkB=5, lw=1.0),
    )

    table = fig.add_axes([0.568, 0.239, 0.39, 0.45])
    table.set_title(
        "Calculated minus earlier energy (eV)", fontsize=13, loc="left", weight="bold", pad=22
    )
    table.set_xlim(0, 1)
    table.set_ylim(5.5, -0.65)
    table.set_axis_off()
    cols = [(0.025, "left"), (0.427, "right"), (0.656, "right"), (0.975, "right")]
    for (pos, align), label in zip(
        cols, ("Gap (Å)", "Calculated", "Earlier", "Difference"), strict=True
    ):
        table.text(pos, 0, label, color=MUTED, ha=align, va="center", size=10.4, weight="bold")
    for i, gap in enumerate((0.20, 0.15, 0.10, 0.05, 0.0), start=1):
        if i % 2:
            table.axhspan(i - 0.5, i + 0.5, color=SHADE, lw=0)
        a, b = float(curve(gap)), previous(gap)
        entries = (f"{gap:.2f}", f"{a:z.2f}", f"{b:z.2f}", f"{a - b:z.2f}")
        for j, ((pos, align), text) in enumerate(zip(cols, entries, strict=True)):
            table.text(
                pos,
                i,
                text.replace("-", "−"),
                va="center",
                ha=align,
                size=11.8,
                color=GREEN if j == 3 else INK,
                weight="bold" if j == 3 else "normal",
            )

    fig.text(
        0.045,
        0.084,
        "Both curves exclude the direct repulsion between the nuclei. The full potential still rises as the pair gets closer.",
        color=MUTED,
    )
    fig.text(
        0.045,
        0.04,
        "The zero point on the distance axis represents two charges at one site. The closest samples overlap at this scale.",
        color=MUTED,
    )
    fig.savefig(out / "potential.png", dpi=155)


def _power(exponent):
    return "10" + str(int(exponent)).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))


def _number(log_gain):
    exponent = int(np.floor(log_gain))
    base = round(10 ** (log_gain - exponent), 2)
    if base == 10.0:
        base, exponent = 1.0, exponent + 1
    return f"{base:.2f} × {_power(exponent)}"


def _gains(rows, out):
    if len({r["material"] for r in rows}) != len(rows) or any(
        r["variant"] != "direct" for r in rows
    ):
        raise ValueError("leaders.csv must have one direct calculation per crystal")
    rows = sorted(rows, key=lambda r: -float(r["log10_gain"]))
    gain = np.array([float(r["log10_gain"]) for r in rows])
    factor = 10 ** np.array([float(r["log10_gain_change"]) for r in rows])
    if not np.isfinite([gain, factor]).all():
        raise ValueError("nonfinite energy gain")
    fig = _chart(
        "How the new potential changes the energy return",
        "Best gain for each crystal at 300 K    /    The earlier quadratic is evaluated at the same pair, strain and phase.",
        7.55,
    )
    ax = fig.add_axes([0.205, 0.246, 0.205, 0.469])
    balance = fig.add_axes([0.491, 0.246, 0.46, 0.469])
    y = np.arange(len(rows))
    for panel, title, label in (
        (ax, "Gain vs earlier model", "Multiplier on the earlier gain"),
        (
            balance,
            "Fusion energy per unit of drive work",
            "Energy gain Q    /    logarithmic scale",
        ),
    ):
        panel.set_title(title, fontsize=12.8, weight="bold", loc="left", pad=17)
        panel.set_xlabel(label, labelpad=9)
        panel.set_yticks(y)
        panel.set_ylim(len(rows) - 0.5, -0.5)
        panel.tick_params(length=0, pad=9)
        panel.set_axisbelow(True)
        panel.grid(axis="x", color=GRID, lw=0.8)
        for i in range(0, len(rows), 2):
            panel.axhspan(i - 0.5, i + 0.5, color=SHADE, lw=0, zorder=-1)
    ax.set_yticklabels([NAMES.get(row["material"], row["material"]) for row in rows])
    balance.set_yticklabels([])
    ax.set_xlim(min(0.93, min(factor) - 0.1), max(2.12, max(factor) + 0.35))
    ax.set_xticks([1, 1.5, 2], labels=["1×", "1.5×", "2×"])
    ax.axvline(1, color=MUTED, lw=0.9)
    ax.barh(y, factor - 1, left=1, color=GREEN, height=min(0.36, 0.04 * len(rows)))
    balance.set_xlim(min(-120, min(gain) - 6), max(3, max(gain) + 26))
    ticks = np.arange(0, balance.get_xlim()[0] - 0.1, -20)
    balance.set_xticks(ticks, ["1" if n == 0 else _power(n) for n in ticks])
    balance.axvline(0, color=ORANGE, lw=1.7, ls="--")
    balance.text(
        0,
        1.067,
        "Break-even",
        ha="right",
        color=ORANGE,
        weight="bold",
        transform=balance.get_xaxis_transform(),
    )
    balance.scatter(gain, y, color=BLUE, s=65, edgecolors="white", linewidths=0.85, zorder=3)
    for i, (f, q) in enumerate(zip(factor, gain, strict=True)):
        ax.annotate(
            f"{f:.2f}×",
            (f, i),
            xytext=(7, 0),
            va="center",
            color=GREEN,
            textcoords="offset points",
            weight="bold",
        )
        balance.annotate(
            _number(q),
            (q, i),
            xytext=(8, 0),
            va="center",
            textcoords="offset points",
            weight="bold",
            color=BLUE,
        )

    fig.text(
        0.045,
        0.101,
        "Each row uses the finest available outer electronic mesh for that pair and strain. The inner calculation uses the Γ point.",
        color=MUTED,
    )
    fig.text(
        0.045,
        0.056,
        "Q counts all primary fusion energy and assumes perfect drive coupling. At Q = 1, fusion would repay the drive work.",
        color=MUTED,
    )
    fig.savefig(out / "gains.png", dpi=155)


def render(source, out):
    source, out = Path(source), Path(out)
    out.mkdir(exist_ok=True, parents=True)
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": INK,
            "font.size": 11,
            **{f"axes.spines.{side}": False for side in ("top", "right", "left", "bottom")},
        }
    ):
        _potential(_read(source / "points.csv"), out)
        _gains(_read(source / "leaders.csv"), out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--out", type=Path, required=True)
    render(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
