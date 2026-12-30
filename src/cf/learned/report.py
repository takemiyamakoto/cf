"""Merge finished runs into tables and one figure. Uses cf scores only."""

from __future__ import annotations

import statistics
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from ..study import save_csv
from .search import FITS, METHODS, TRACE
from .store import read_rows

LABELS = {
    "learn": "kamotsu learn",
    "quadratic": "Quadratic model",
    "boxes": "Boxes, no model",
    "sobol": "Sobol samples",
    "evolution": "SciPy evolution",
    "cobyqa": "SciPy COBYQA",
}
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
COLORS = {"learn": "#257de0", "quadratic": "#f47230", "cobyqa": "#00b894"}
GRAY = "#9a9a9a"


def load(directory):
    """Traces of every seed: {method: {seed: [row, ...]}} in evaluation order."""
    runs = {}
    for path in sorted(Path(directory).glob("seed-*/trace.csv")):
        for row in read_rows(path):
            runs.setdefault(row["method"], {}).setdefault(int(row["seed"]), []).append(row)
    if not runs:
        raise ValueError(f"no finished evaluations below {directory}")
    return {m: runs[m] for m in METHODS if m in runs}


def progress(rows):
    """Best valid cf score after each evaluation. NaN until there is one."""
    best = np.nan
    values = []
    for row in rows:
        if row["status"] == "ok":
            best = np.nanmax([best, float(row["gain"])])
        values.append(best)
    return np.array(values)


def curves(runs):
    """Curves by method, for the seeds and evaluation count that all methods finished."""
    seeds = sorted(set.intersection(*(set(s) for s in runs.values())))
    if not seeds:
        raise ValueError("the methods have no finished seed in common")
    count = min(len(rows) for by_seed in runs.values() for s, rows in by_seed.items() if s in seeds)
    return seeds, {
        m: np.array([progress(by_seed[s])[:count] for s in seeds]) for m, by_seed in runs.items()
    }


def summarize(runs, initial):
    seeds, best = curves(runs)
    count = next(iter(best.values())).shape[1]
    top = max(float(np.nanmax(c)) for c in best.values())
    rows = []
    for method, curve in best.items():
        final = curve[:, -1]
        # Evaluations needed to come within one decade of the best value any run found.
        reached = [int(np.argmax(c >= top - 1)) + 1 if c[-1] >= top - 1 else None for c in curve]
        done = [r for r in reached if r is not None]
        traces = [row for s in seeds for row in runs[method][s][:count]]
        predicted = [
            abs(float(r["predicted"]) - float(r["gain"]))
            for r in traces
            if r["source"] == "model" and r["status"] == "ok"
        ]
        row = {"method": method, "seeds": len(seeds), "evaluations": count}
        for n in sorted({initial, (initial + count) // 2, count}):
            row[f"median_best_at_{n}"] = float(np.median(curve[:, n - 1]))
        row |= {
            "worst_final": float(final.min()),
            "best_final": float(final.max()),
            "seeds_within_1_decade": len(done),
            "median_evaluations_to_1_decade": statistics.median(done) if done else None,
            "invalid": sum(r["status"] != "ok" for r in traces),
            "model_proposals": len(predicted),
            "median_proposal_error": statistics.median(predicted) if predicted else None,
        }
        if "learn" in best and method != "learn":
            lead = best["learn"][:, -1] - final
            row |= {
                "learn_median_lead": float(np.median(lead)),
                "learn_wins": int((lead > 0.05).sum()),
                "learn_losses": int((lead < -0.05).sum()),
            }
        else:
            row |= dict.fromkeys(("learn_median_lead", "learn_wins", "learn_losses"))
        rows.append(row)
    return rows


def figure(runs, initial, path):
    seeds, best = curves(runs)
    count = next(iter(best.values())).shape[1]
    order = sorted(best, key=lambda m: -np.median(best[m][:, -1]))
    fig = Figure(figsize=(12, 5), facecolor="white")
    left = fig.add_axes((0.06, 0.12, 0.40, 0.70))
    right = fig.add_axes((0.70, 0.12, 0.285, 0.70))
    x = np.arange(1, count + 1)
    for m in reversed(order):
        shown = x >= initial
        left.plot(
            x[shown],
            np.median(best[m], axis=0)[shown],
            color=COLORS.get(m, GRAY),
            lw=2,
            solid_capstyle="round",
            zorder=3 if m in COLORS else 2,
        )
    ends = np.array([np.median(best[m][:, -1]) for m in order])
    low, high = left.get_ylim()
    gap = (high - low) * 0.062
    spots = ends.copy()
    for i in range(1, len(spots)):
        spots[i] = min(spots[i], spots[i - 1] - gap)
    for m, end, spot in zip(order, ends, spots, strict=True):
        edge = count + 0.022 * count
        left.plot(
            [count, edge, edge + 0.03 * count],
            [end, end, spot],
            color="#bdbdbd",
            lw=0.8,
            clip_on=False,
        )
        left.text(
            edge + 0.04 * count,
            spot,
            LABELS[m],
            va="center",
            fontsize=9.5,
            color=INK if m in COLORS else MUTED,
            fontweight="bold" if m == "learn" else "normal",
        )
    left.set_xlim(initial, count)
    left.set_xlabel("cf evaluations used")
    left.set_ylabel("Best score so far, log₁₀ added energy / work")
    left.set_title("Median across seeds", loc="left", fontsize=11, color=INK)
    for y, m in enumerate(order):
        color = COLORS.get(m, GRAY)
        final = best[m][:, -1]
        right.scatter(
            final,
            y + np.linspace(-0.2, 0.2, len(seeds)),
            s=64,
            color=color,
            alpha=0.75,
            ec="white",
            lw=1.2,
            zorder=3,
        )
        right.plot([np.median(final)] * 2, [y - 0.34, y + 0.34], color=INK, lw=2, zorder=4)
    right.set_yticks(range(len(order)), [LABELS[m] for m in order])
    right.set_ylim(len(order) - 0.45, -0.55)
    right.set_xlabel("Best score, log₁₀ added energy / work")
    right.set_title(f"Each seed after {count} (bar: median)", loc="left", fontsize=11, color=INK)
    for ax, axis in ((left, "both"), (right, "x")):
        ax.grid(axis=axis, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=MUTED, labelsize=9.5)
        ax.xaxis.label.set_color(MUTED)
        ax.yaxis.label.set_color(MUTED)
    fig.text(
        0.06, 0.93, f"Search methods at equal numbers of cf calculations, {len(seeds)} seeds",
        fontsize=13, fontweight="bold", color=INK,
    )  # fmt: skip
    fig.savefig(path, dpi=170)


def write(directory, out, initial):
    directory, out = Path(directory), Path(out)
    runs = load(directory)
    out.mkdir(parents=True, exist_ok=True)
    traces = [row for m in runs.values() for s in sorted(m) for row in m[s]]
    save_csv(out / "evaluations.csv", [{k: r[k] for k in TRACE} for r in traces])
    fits = [r for p in sorted(directory.glob("seed-*/fits.csv")) for r in read_rows(p)]
    if fits:
        save_csv(out / "fits.csv", [{k: r.get(k, "") for k in FITS} for r in fits])
    for name in ("heldout.csv", "best.csv", "scan.csv", "settings.json"):
        if (directory / name).exists():
            (out / name).write_bytes((directory / name).read_bytes())
    summary = summarize(runs, initial)
    save_csv(out / "summary.csv", summary)
    figure(runs, initial, out / "progress.png")
    return summary
