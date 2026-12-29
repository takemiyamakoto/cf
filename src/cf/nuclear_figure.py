"""Compare the singlet calculation, published chiral benchmark and conditional bound."""

import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from .inner_figure import NAMES, SHADE, _number, _power, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE


def _gains(rows, out):
    if len({r["material"] for r in rows}) != len(rows):
        raise ValueError("leaders.csv must contain one row per crystal")
    rows = sorted(rows, key=lambda r: -float(r["log10_gain"]))
    singlet, chiral, bound = np.array(
        [
            [float(row[key]) for row in rows]
            for key in ("log10_gain", "log10_chiral_gain", "log10_bound")
        ]
    )
    if not np.isfinite([singlet, chiral, bound]).all():
        raise ValueError("all logarithmic gains and bounds must be finite")
    if np.any(singlet > bound + 1e-10):
        raise ValueError("singlet gain exceeds the reported bound")

    fig = Figure(figsize=(13.2, 7.75), facecolor="white")
    fig.text(
        0.045, 0.91, "How close does fusion come to repaying the drive?", weight="bold", size=20
    )
    fig.text(
        0.045,
        0.848,
        "Q is fusion energy divided by positive drive work. "
        "Each row holds the pair, strain and pulse settings fixed across models.",
        color=MUTED,
        size=11.4,
    )
    table = fig.add_axes([0.045, 0.263, 0.444, 0.493])
    plot = fig.add_axes([0.502, 0.263, 0.453, 0.493])
    y = np.arange(len(rows))
    for ax in (table, plot):
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_yticks([])
        for i in range(0, len(rows), 2):
            ax.axhspan(i - 0.5, i + 0.5, lw=0, color=SHADE, zorder=-1)

    table.set_xlim(0, 1)
    table.set_xticks([])
    header = dict(weight="bold", size=11.3, va="center")
    table.text(0.015, 1.074, "Crystal", transform=table.transAxes, **header)
    for i, row in enumerate(rows):
        name = NAMES.get(row["material"], row["material"])
        table.text(0.015, i, name, va="center")

    # Label the two estimates in separate columns. On a scale of a hundred
    # decades their x positions can coincide, so stagger their symbols in y.
    for x, values, name, color, marker, offset in (
        (0.395, singlet, "Singlet Q", BLUE, "o", -0.146),
        (0.704, chiral, "Chiral Q", GREEN, "D", 0.146),
    ):
        table.scatter(
            x, 1.074, s=47, marker=marker, color=color, transform=table.transAxes, clip_on=False
        )
        table.text(x + 0.034, 1.074, name, color=color, transform=table.transAxes, **header)
        for i, value in enumerate(values):
            table.text(x - 0.012, i, _number(value), color=color, weight="bold", va="center")
        plot.scatter(values, y + offset, marker=marker, s=43, color=color, lw=0, zorder=3)

    plot.set_axisbelow(True)
    plot.grid(axis="x", lw=0.8, color=GRID)
    left = 20 * np.floor((min(singlet.min(), chiral.min(), bound.min()) - 4) / 20)
    right = max(3, singlet.max() + 3, chiral.max() + 3, bound.max() + 3)
    plot.set_xlim(left, right)
    step = 20 * max(1, np.ceil((right - left) / 150))
    ticks = np.arange(step * np.ceil(left / step), right + 0.01, step)
    plot.set_xticks(ticks, ["1" if v == 0 else _power(v) for v in ticks])
    plot.tick_params(length=0, pad=8)
    plot.set_xlabel("Energy gain Q    /    logarithmic scale", labelpad=8)
    plot.axvline(0, color=ORANGE, lw=1.65, ls="--")
    plot.text(
        0,
        1.074,
        "Break-even",
        transform=plot.get_xaxis_transform(),
        ha="right",
        color=ORANGE,
        **header,
    )
    plot.scatter(
        0.02,
        1.074,
        marker="|",
        s=118,
        color=INK,
        linewidth=2.1,
        transform=plot.transAxes,
        clip_on=False,
    )
    plot.text(0.05, 1.074, "Conditional upper bound", transform=plot.transAxes, **header)
    plot.scatter(bound, y, marker="|", s=118, color=INK, linewidth=2.1, zorder=3)
    for i, value in enumerate(bound):
        # Leave the break-even line clear if a future bound approaches it.
        if value < -0.27 * (right - left):
            plot.annotate(
                _number(value),
                (value, i),
                xytext=(6, 0),
                textcoords="offset points",
                va="center",
                size=10.3,
            )

    fig.text(
        0.045,
        0.111,
        "The singlet model uses central forces and a 1/9 spin weight. "
        "The published chiral benchmark includes tensor forces and uses contact matching.",
        color=MUTED,
        size=10.7,
    )
    fig.text(
        0.045,
        0.060,
        "The bound allows any state in 40 levels and credits 4.1 MeV per reaction. "
        "It assumes a passive nuclear surface with Re[u′(R)/u(R)] ≥ 0.",
        color=MUTED,
        size=10.7,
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
            "font.size": 11,
            **{f"axes.spines.{side}": False for side in ("top", "right", "left", "bottom")},
        }
    ):
        _gains(_read(source / "leaders.csv"), out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/nuclear"))
    parser.add_argument("--out", type=Path, required=True)
    render(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
