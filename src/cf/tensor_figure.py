"""Plot the singlet and combined return at matched crystal and pulse settings."""

import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from .inner_figure import NAMES, SHADE, _number, _power, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE


def _key(r):
    return tuple(r[k] for k in ("material", "strain", "bond", "mesh", "phase_deg"))


def render(source, out):
    source, out = Path(source), Path(out)
    out.mkdir(exist_ok=True, parents=True)
    rows = sorted(_read(source / "leaders.csv"), key=lambda r: -float(r["log10_gain"]))
    if len({_key(r)[0] for r in rows}) != len(rows):
        raise ValueError("duplicate crystal in leader table")
    alt = {(_key(r), r["case"]): float(r["log10_gain"]) for r in _read(source / "variations.csv")}
    j0, j2, total = np.array(
        [[float(r[k]) for r in rows] for k in ("log10_j0_gain", "log10_j2_gain", "log10_gain")]
    )
    if not np.allclose(np.log10(10**j0 + 10**j2), total, atol=1.0e-10, rtol=0):
        raise ValueError("inconsistent partial gains")
    soft, hard = np.array([[alt[_key(r), case] for r in rows] for case in ("soft", "hard")])
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": MUTED,
            "axes.labelcolor": MUTED,
            "axes.axisbelow": True,
            **{f"axes.spines.{s}": False for s in ("left", "right", "bottom", "top")},
        }
    ):
        fig = Figure(figsize=(13.5, 8.3), facecolor="white")
        fig.text(0.045, 0.924, "How much does the tensor channel add?", size=21, weight="bold")
        fig.text(
            0.045,
            0.865,
            "Energy gain Q is fusion energy divided by positive drive work. "
            "The two calculations use the same pulse and crystal for each row.",
            color=MUTED,
            size=11.5,
        )
        # The overview gives the distance to break-even. A second scale
        # resolves the difference between the two microscopic models.
        overview = fig.add_axes([0.05, 0.752, 0.884, 0.055])
        overview.set(yticks=[], xlim=(-110, 1.5), ylim=(-1, 1))
        overview.set_xticks(
            [-100, -80, -60, -40, -20, 0], [_power(k) for k in range(-100, 0, 20)] + ["1"]
        )
        overview.tick_params(length=0, pad=0)
        overview.hlines(0, -110, 0, color=GRID, lw=3)
        overview.scatter(total, np.zeros(len(total)), s=42, color=GREEN, zorder=3)
        overview.vlines(0, -0.5, 0.5, color=ORANGE, lw=2.4)
        overview.text(0, 0.68, "Break-even", ha="center", color=ORANGE, weight="bold")
        overview.text(
            total.max() + 2,
            0.43,
            "Best combined Q   " + _number(total.max()),
            color=GREEN,
            weight="bold",
        )
        tab = fig.add_axes([0.043, 0.173, 0.545, 0.455])
        detail = fig.add_axes([0.615, 0.173, 0.34, 0.455])
        y = np.arange(len(rows))
        for ax in (tab, detail):
            ax.set(yticks=[], ylim=(len(rows) - 0.5, -0.5))
            for i in y[::2]:
                ax.axhspan(i - 0.5, i + 0.5, facecolor=SHADE, lw=0, zorder=-3)
        tab.set(xlim=(0, 1), xticks=[])
        for col, title, color in [
            (0.012, "Crystal", INK),
            (0.32, "Singlet Q", BLUE),
            (0.55, "Tensor Q", MUTED),
            (0.78, "Combined Q", GREEN),
        ]:
            tab.text(col, 1.065, title, weight="bold", color=color, transform=tab.transAxes)
        for i, r in enumerate(rows):
            tab.text(0.012, i, NAMES.get(r["material"], r["material"]), va="center")
            for x, gain, color in [(0.32, j0, BLUE), (0.55, j2, MUTED), (0.78, total, GREEN)]:
                tab.text(
                    x,
                    i,
                    _number(gain[i]),
                    va="center",
                    color=color,
                    weight="bold" if color == GREEN else "normal",
                )
        detail.text(0, 1.065, "Singlet to combined Q", transform=detail.transAxes, weight="bold")
        xmin = 2 * np.floor(j0.min() / 2)
        xmax = 2 * np.ceil(hard.max() / 2)
        ticks = np.arange(xmin, xmax + 1, 2)
        detail.set_xticks(ticks, [_power(x) for x in ticks])
        detail.set_xlim(xmin - 0.35, xmax + 0.55)
        detail.tick_params(length=0, pad=6)
        detail.grid(axis="x", color=GRID, lw=0.8)
        detail.hlines(y, j0, total, lw=1.6, color=MUTED)
        detail.hlines(y, soft, hard, color=GREEN, lw=9, alpha=0.28)
        detail.scatter(j0, y, s=30, color=BLUE, zorder=3)
        detail.scatter(total, y, s=36, color=GREEN, zorder=3)
        fig.text(
            0.045,
            0.085,
            "Each row uses the highest combined gain on that crystal’s preferred electronic grids. "
            "The shaded range varies the tensor cutoff from 1.0 to 1.6 fm⁻¹.",
            color=MUTED,
            size=10.4,
        )
        fig.text(
            0.045,
            0.043,
            "Both axes are logarithmic. The tensor contribution uses one interaction in the transition amplitude. "
            "The range covers only this cutoff check.",
            color=MUTED,
            size=10.4,
        )
        fig.savefig(out / "gains.png", dpi=150)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/tensor"))
    parser.add_argument("--out", type=Path, required=True)
    render(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
