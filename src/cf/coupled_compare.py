"""Compare reaction models at exactly matched crystal and pulse settings."""

import argparse
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

from . import study
from .inner_figure import NAMES, SHADE, _number, _power, _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE

KEY = ("material", "strain", "bond", "mesh", "variant", "phase_deg")


def _key(row):
    return tuple(row[k] for k in KEY)


def compare(source, earlier):
    before, fixed, current = (
        _read(path / "driven.csv") for path in (earlier, source / "fixed", source)
    )
    old, control, now = ({_key(r): r for r in rows} for rows in (before, fixed, current))
    if not (
        old.keys() == control.keys() == now.keys()
        and len(now) == len(before) == len(fixed) == len(current)
    ):
        raise ValueError("runs do not have one-to-one crystal and pulse matches")
    result = []
    for key, r in now.items():
        prev = old[key]
        ref = control[key]
        for other in (prev, ref):
            for field in (
                "levels",
                "dx_a",
                "steps",
                "temperature_k",
                "duration_fs",
                "positive_work_ev",
            ):
                if not np.isclose(float(r[field]), float(other[field]), rtol=1.0e-6, atol=0.0):
                    raise ValueError(f"unequal {field} in paired comparison")
        if abs(float(ref["log10_j0_gain"]) - float(prev["log10_j0_gain"])) > 1.0e-6:
            raise ValueError("singlet changed in fixed-channel control")
        result.append(
            dict(zip(KEY, key, strict=True))
            | {
                f"{prefix}_{field}": float(row[field])
                for prefix, row in (("first", prev), ("fixed", ref), ("coupled", r))
                for field in ("log10_gain", "log10_j0_gain", "log10_j2_gain")
            }
        )
    matched = {_key(r): r for r in result}
    return result, [matched[_key(r)] for r in _read(source / "leaders.csv")]


def plot(leaders, out):
    first, fixed, refit = np.array(
        [[float(row[p + "_log10_gain"]) for row in leaders] for p in ("first", "fixed", "coupled")]
    )
    with mpl.rc_context(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "xtick.color": MUTED,
            "axes.axisbelow": True,
            **{f"axes.spines.{s}": False for s in ("top", "bottom", "left", "right")},
        }
    ):
        fig = Figure(figsize=(13.8, 8.1), facecolor="white")
        fig.text(
            0.045,
            0.919,
            "Repeated tensor interactions and the energy budget",
            weight="bold",
            size=20,
        )
        fig.text(
            0.045,
            0.856,
            "Each row compares the same crystal, strain and drive. "
            "Gain Q is primary fusion energy divided by positive drive work.",
            size=11.8,
            color=MUTED,
        )
        ax = fig.add_axes([0.048, 0.722, 0.895, 0.085])
        for y, vals, color in [(2, first, BLUE), (1, fixed, MUTED), (0, refit, GREEN)]:
            ax.hlines(y, -110, 0, color=GRID, lw=0.9)
            ax.scatter(vals, np.full(len(vals), y), color=color, s=22, zorder=3)
        ax.set(yticks=[], xlim=(-110, 2), ylim=(-0.7, 2.7))
        ax.axvline(0, color=ORANGE, lw=2)
        ax.text(-1.5, 1, "Break-even", ha="right", va="center", color=ORANGE, weight="bold")
        ax.set_xticks(
            [-100, -80, -60, -40, -20, 0], [_power(k) for k in range(-100, 0, 20)] + ["1"]
        )
        ax.tick_params(length=0, pad=4)
        ax.text(
            -92,
            1,
            "All ten structures on a logarithmic scale",
            color=MUTED,
            va="center",
            bbox=dict(facecolor="white", edgecolor="none", pad=4),
        )
        tab = fig.add_axes([0.045, 0.171, 0.91, 0.433])
        tab.set(xticks=[], yticks=[], xlim=(0, 1), ylim=(len(leaders) - 0.5, -0.5))
        for row in range(0, len(leaders), 2):
            tab.axhspan(row - 0.5, row + 0.5, lw=0, color=SHADE)
        for x, title, color in [
            (0.012, "Crystal", INK),
            (0.242, "First order", BLUE),
            (0.435, "Iterated, fixed inputs", MUTED),
            (0.642, "Iterated, refitted", GREEN),
            (0.843, "Spin-2 part¹", INK),
        ]:
            tab.text(
                x, 1.057, title, transform=tab.transAxes, color=color, weight="bold", size=11.3
            )
        for i, r in enumerate(leaders):
            name = NAMES.get(r["material"], r["material"])
            tab.text(0.012, i, name, va="center")
            for x, v, color in [(0.242, first, BLUE), (0.435, fixed, MUTED), (0.642, refit, GREEN)]:
                tab.text(
                    x,
                    i,
                    _number(v[i]),
                    color=color,
                    va="center",
                    weight="bold" if color == GREEN else "normal",
                )
            tab.text(
                0.843,
                i,
                _number(float(r["coupled_log10_j2_gain"])),
                va="center",
            )
        fig.text(
            0.045,
            0.092,
            "¹ Contribution to the refitted gain from the spin-2 entrance. "
            "Each crystal uses its best direct setting on the preferred electronic grids.",
            size=10.7,
            color=MUTED,
        )
        fig.text(
            0.045,
            0.047,
            "The nuclear models disagree with free-beam benchmarks. "
            "The absolute gains are sensitivity estimates and remain far below 1.",
            size=10.7,
            color=MUTED,
        )
        fig.savefig(out / "gains.png", dpi=145)


def render(source, earlier, out):
    source, earlier, out = map(Path, (source, earlier, out))
    out.mkdir(exist_ok=True, parents=True)
    rows, leaders = compare(source, earlier)
    study.save_csv(out / "comparison.csv", rows)
    study.save_csv(out / "comparison_leaders.csv", leaders)
    plot(leaders, out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/coupled"))
    parser.add_argument("--earlier", type=Path, default=Path("results/tensor"))
    parser.add_argument("--out", type=Path, required=True)
    render(**vars(parser.parse_args(argv)))


if __name__ == "__main__":
    main()
