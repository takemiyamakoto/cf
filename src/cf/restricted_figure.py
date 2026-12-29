"""Compare scalar overlap accuracy, admissible bases and threshold radius scans."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.ticker import NullLocator

from .inner_figure import _read
from .path_figure import BLUE, GREEN, GRID, INK, MUTED, ORANGE
from .restricted_benchmark import RANKS

RADII = range(24, 37)
WIDTHS = range(15, 19)
STYLES = ((BLUE, "o", 8.5), (ORANGE, "^", 5.5), (GREEN, "s", 6.5), ("#75509D", "D", 6))


def _tables(source):
    errors = {k: {} for k in RANKS}
    for row in _read(source / "projection.csv"):
        key = tuple(row[f] for f in ("length_fm", "split_fm", "bra", "ket"))
        k = int(row["rank"])
        e = float(row["abs_error"])
        if k not in errors or key in errors[k] or not np.isfinite(e) or e < 0:
            raise ValueError("invalid scalar overlap benchmark")
        errors[k][key] = e
    if len(errors[0]) != 12 or any(t.keys() != errors[0].keys() for t in errors.values()):
        raise ValueError("incomplete scalar overlap benchmark")
    worst = {k: max(t.values()) for k, t in errors.items()}

    checks = {}
    for row in _read(source / "screen.csv"):
        key = tuple(int(row[f]) for f in ("rank", "split_fm", "entrance", "products", "J"))
        if key in checks:
            raise ValueError("duplicate spin check")
        if int(row["norm_failure"]) or int(row["energy_failure"]):
            checks[key] = None
        else:
            checks[key] = row
    configs = list(product(RADII, WIDTHS, WIDTHS))
    if set(checks) != set(product(RANKS, RADII, WIDTHS, WIDTHS, (0, 2))):
        raise ValueError("incomplete spin checks")
    counts = dict.fromkeys(RANKS, 0)
    reference = {}
    for k in RANKS:
        for s, d, p in configs:
            pair = [checks[k, s, d, p, j] for j in (0, 2)]
            if None in pair:
                continue
            counts[k] += 1
            if k < len(STYLES) and d == p == 16:
                reference[k, s] = sum(float(v["weighted_threshold_kev_b"]) for v in pair)

    points = {}
    for row in _read(source / "convergence.csv"):
        k, s = int(row["tail_rank"]), int(row["split_fm"])
        if (
            k >= len(STYLES)
            or int(row["product_start"]) != s
            or tuple(int(row[f]) for f in ("grid", "closed", "entrance", "products"))
            != (9, 9, 16, 16)
        ):
            continue
        total = float(row["sp_kev_b"]) + float(row["sn_kev_b"])
        key = k, s
        if (
            key in points
            or key not in reference
            or not np.isclose(total, reference[key], rtol=1.0e-8, atol=0)
        ):
            raise ValueError(f"inconsistent threshold at rank {k}, radius {s} fm")
        points[key] = total
    if points.keys() != reference.keys():
        raise ValueError("incomplete threshold scan")
    return worst, counts, points


def render(source, out):
    worst, counts, points = _tables(Path(source) / "expanded/scattering")
    fig = Figure(figsize=(13.5, 9.1), facecolor="white")

    def text(x, y, label, size=11, color=INK, weight="normal", **kw):
        fig.text(x, y, label, fontsize=size, color=color, weight=weight, va="center", **kw)

    text(
        0.043,
        0.947,
        "The D–D S factor remains sensitive to the matching radius",
        20,
        weight="bold",
    )
    text(
        0.043,
        0.900,
        "Projection rank counts the radial functions used to remove the exterior tail from each side of the exchange kernel.",
        color=MUTED,
    )

    def chart(rect):
        ax = fig.add_axes(rect)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.tick_params(length=0, pad=7, colors=MUTED, labelsize=10.5)
        return ax

    text(0.043, 0.830, "Largest absolute overlap error", 13, weight="bold")
    text(0.043, 0.797, "Maximum across 12 scalar tests, on a logarithmic scale", 10.5, MUTED)
    text(0.540, 0.830, "Configurations passing both spin checks", 13, weight="bold")
    text(
        0.540, 0.797, "208 combinations of matching radius and radial widths per rank", 10.5, MUTED
    )
    error = chart([0.086, 0.565, 0.384, 0.202])
    passed = chart([0.573, 0.565, 0.384, 0.202])
    for ax in (error, passed):
        ax.set_xlim(-0.5, len(RANKS) - 0.5)
        ax.set_xticks(range(len(RANKS)), RANKS)
        ax.set_xlabel("Projection rank", color=INK, fontsize=11, labelpad=8)
    error.set_yscale("log")
    error.set_ylim(8e-6, 0.156)
    error.set_yticks([1e-5, 1e-4, 1e-3, 0.01, 0.1], ["10⁻⁵", "10⁻⁴", "10⁻³", "10⁻²", "10⁻¹"])
    error.yaxis.set_minor_locator(NullLocator())
    passed.set_ylim(0, 67)
    passed.set_yticks(range(0, 61, 15))
    for i, k in enumerate(RANKS):
        value = worst[k]
        color = STYLES[k][0] if k < len(STYLES) else MUTED
        error.vlines(i, 1e-5, value, color=GRID, lw=3)
        error.plot(i, value, "o", ms=7.5, mec="white", color=color)
        label = f"{value:.2g}" if value >= 0.0001 else f"{value * 1e5:.2g}×10⁻⁵"
        error.annotate(
            label,
            (i, value),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            color=INK,
            fontsize=10,
            bbox=dict(facecolor="white", edgecolor="none", pad=0.65),
        )
        passed.bar(i, counts[k], width=0.62, color=color)
        passed.text(
            i,
            counts[k] + 2,
            str(counts[k]),
            ha="center",
            va="bottom",
            color=INK,
            fontsize=11,
            weight="bold",
        )

    text(0.043, 0.435, "Total D–D fusion S(0) at the common matching radius", 13, weight="bold")
    text(
        0.043,
        0.400,
        "16 radial widths in each open channel. Only radii passing both spin checks are shown.",
        10.5,
        MUTED,
    )
    curve = chart([0.092, 0.114, 0.866, 0.257])
    curve.set_xlim(27.8, 36.2)
    curve.set_xticks(range(28, 37))
    curve.set_xlabel("Matching radius (fm)", labelpad=8, color=INK, fontsize=11)
    curve.set_ylim(100, 156)
    curve.set_yticks(range(100, 156, 10))
    curve.set_ylabel("S(0)  (keV·b)", labelpad=10, color=INK, fontsize=11)
    for k, (color, marker, size) in enumerate(STYLES):
        radii = sorted(s for rank, s in points if rank == k)
        curve.plot(
            radii,
            [points[k, s] for s in radii],
            marker=marker,
            ms=size,
            mec="white",
            mew=0.7,
            color=color,
            lw=1.35 if k == 1 else 2.2,
            ls="--" if k == 1 else "-",
            label=f"Rank {k}",
        )
    curve.legend(
        ncol=4,
        loc="center right",
        bbox_to_anchor=(1.01, 1.113),
        frameon=False,
        labelcolor=INK,
        fontsize=10.5,
        handlelength=2,
        handletextpad=0.5,
        columnspacing=1.4,
    )
    text(
        0.043,
        0.026,
        "Each spin sector must have positive definite overlap and shifted energy matrices. The plotted S factors sum the proton and neutron branches.",
        10,
        MUTED,
    )
    fig.savefig(out, dpi=160)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", default=Path("results/restricted"))
    folder = parser.parse_args().source
    render(folder, folder / "projection.png")
