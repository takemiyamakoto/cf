"""Search hot D-T plasma states with Makoto Learn, scored by cf.energy.hot.

The question is the least n_e tau_E for a gain of 1, with one confinement time for
heat and fast ions. cf.energy.hot already answers it with a constrained search. That
answer is used here only to judge the methods. No search ever sees it.
See docs/plasma_search.md.
"""

from __future__ import annotations

import argparse
import csv
import math
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from functools import partial
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc

from ..learned.makoto import Kamotsu, LearnError, find_binary
from .fuels import KEV_J
from .hot import Limits, Plasma, optimize

NAMES = ("te_kev", "ti_kev", "beam_kev", "beam_fraction", "deuterium")
LOW = np.array([math.log(3), math.log(3), math.log(60), 0.002, 0.02])
HIGH = np.array([math.log(40), math.log(60), math.log(400), 0.45, 0.60])
GRID = 1000  # integer steps per setting. The learner reads integers only.

INITIAL, BUDGET, STEP = 32, 95, 3  # shared first states, states per run, states per round
NEAREST = 36  # rows given to a model
WORST = 1200  # cost of a state that no confinement time can hold
PENALTY = 400  # cost per unit of a broken constraint
FEASIBLE = 1e-9
METHODS = ("learn", "quadratic", "random")
ARCHITECTURES = ("polynomial", "affine")
_LONGEST = math.log(1e25)


def state(point) -> dict[str, float]:
    """Physical settings at one grid point. The first three are spaced in logarithm."""
    x = LOW + np.asarray(point) / GRID * (HIGH - LOW)
    values = [math.exp(v) for v in x[:3]] + [float(v) for v in x[3:]]
    return dict(zip(NAMES, values, strict=True))


def score(settings: dict[str, float], gain: float = 1.0) -> tuple[float, float]:
    """Return n_e tau_E and the largest broken constraint, or infinities.

    Fast ions are lost at the rate of heat, so n_e tau_E appears on both sides of the
    power balance. A shortfall is negative auxiliary heating over the transport loss, or
    slowed beam deuterium that the fuel mix cannot hold over the particle loss.
    """
    try:
        ideal = Plasma(**settings)
        ideal.beam  # rejects a beam that starts below the thermal ions
        if ideal.loss_rate(gain) <= 0:
            return math.inf, math.inf
        # Losing fast ions only raises the requirement, so the ideal case bounds it below.
        low = high = -math.log(ideal.loss_rate(gain))
        while _excess(settings, high, gain) <= 0:
            low, high = high, high + 0.7
            if high > _LONGEST:
                return math.inf, math.inf
        y = (
            brentq(lambda y: _excess(settings, y, gain), low, high, xtol=1e-10)
            if high > low
            else low
        )
    except ValueError:
        return math.inf, math.inf
    n_tau, plasma = math.exp(y), _at(settings, y)
    lost = plasma.thermal_kev * KEV_J / n_tau
    heating = min(plasma.auxiliary(n_tau)) / lost
    supply = plasma.n_d - plasma.source * n_tau
    return n_tau, max(0.0, -heating, -supply)


def _at(settings, y) -> Plasma:
    return Plasma(**settings, n_tau_fast=math.exp(y))


def _excess(settings, y, gain) -> float:
    """Logarithm of n_tau times the allowed loss rate at n_tau = exp(y). Zero at the answer."""
    rate = _at(settings, y).loss_rate(gain)
    return y + math.log(rate) if rate > 0 else -_LONGEST


def cost(n_tau: float, shortfall: float) -> int:
    """Integer for the models, 100 per factor of ten. Lower is better."""
    if not math.isfinite(n_tau):
        return WORST
    return min(WORST, round(100 * math.log10(n_tau / 1e18) + PENALTY * shortfall))


class _Quadratic:
    """Least squares with every square and product, minimized over random points."""

    def __init__(self, rng):
        self.rng = rng

    def _terms(self, points):
        x = (np.asarray(points, float) - self.mean) / self.scale
        i, j = np.triu_indices(x.shape[1])
        return np.c_[np.ones(len(x)), x, x[:, i] * x[:, j]]

    def __call__(self, points, costs, low, high):
        out = []
        for count in (NEAREST, 2 * NEAREST // 3):  # a wide and a narrow fit
            near = np.asarray(points[:count], float)
            self.mean, self.scale = near.mean(0), near.std(0) + 1
            a = self._terms(near)
            ridge = 1e-3 * np.eye(a.shape[1])
            weights = np.linalg.solve(a.T @ a + ridge, a.T @ np.asarray(costs[:count], float))
            trial = self.rng.integers(low, np.add(high, 1), (4000, len(low)))
            out.append(tuple(trial[np.argmin(self._terms(trial) @ weights)]))
        return out


class _Learn:
    """One proposal from each model type. A failure proposes nothing."""

    def __init__(self, learner):
        self.learner, self.failures = learner, 0

    def _one(self, points, costs, box, architecture):
        try:
            return self.learner.minimize(self.learner.fit(architecture, points, costs), box)[0]
        except LearnError:
            return None

    def __call__(self, points, costs, low, high):
        box = SimpleNamespace(low=low, high=high)
        with ThreadPoolExecutor(len(ARCHITECTURES)) as pool:
            found = list(pool.map(partial(self._one, points, costs, box), ARCHITECTURES))
        self.failures += found.count(None)
        return [p for p in found if p is not None]


def search(method: str, seed: int, budget: int = BUDGET, learner=None) -> list[dict]:
    """Score `budget` distinct states and return them in order.

    Every method starts from the same states and moves the same box around its best
    state. Only the proposals differ. Rounds are filled up with random states in the box,
    so the methods always score the same number.
    """
    if method not in METHODS:
        raise ValueError(f"unknown method {method!r}")
    if method == "learn" and learner is None:
        raise ValueError("the learn method needs a learner")
    rng = np.random.default_rng([seed, METHODS.index(method)])
    model = {"learn": lambda: _Learn(learner), "quadratic": lambda: _Quadratic(rng)}
    propose = model[method]() if method in model else lambda *_: []
    rows: dict[tuple[int, ...], dict] = {}

    def add(point, source):
        point = tuple(int(np.clip(v, 0, GRID)) for v in point)
        if point in rows or len(rows) >= budget:
            return
        settings = state(point)
        n_tau, shortfall = score(settings)
        found = {"method": method, "seed": seed, "order": len(rows) + 1, "source": source}
        found |= {"cost": cost(n_tau, shortfall), "n_tau_s_m3": n_tau, "shortfall": shortfall}
        rows[point] = found | settings

    for unit in qmc.Sobol(len(NAMES), seed=seed).random(INITIAL):
        add(np.round(unit * GRID), "initial")
    width = 0.5
    while len(rows) < budget:
        best = min(rows, key=lambda p: rows[p]["cost"])
        before, start = rows[best]["cost"], len(rows)
        low = [max(0, int(v - width * GRID / 2)) for v in best]
        high = [min(GRID, int(v + width * GRID / 2) + 1) for v in best]
        usable = [p for p in rows if rows[p]["cost"] < WORST]
        near = sorted(usable, key=lambda p: np.abs(np.subtract(p, best)).max())[:NEAREST]
        for point in propose(near, [rows[p]["cost"] for p in near], low, high):
            add(point, "model")
        while len(rows) < min(budget, start + STEP):
            add(rng.integers(low, np.add(high, 1)), "random")
        improved = min(r["cost"] for r in rows.values()) < before
        width = min(0.6, 1.3 * width) if improved else 0.7 * width
        if width < 0.03:
            width = 0.25  # look further out again instead of stopping
    failures = getattr(propose, "failures", 0)
    return [row | {"learner_failures": failures} for row in rows.values()]


def feasible(rows: list[dict]) -> list[dict]:
    return [r for r in rows if math.isfinite(r["n_tau_s_m3"]) and r["shortfall"] <= FEASIBLE]


def progress(rows: list[dict], budget: int) -> np.ndarray:
    """Least n_e tau_E so far among states that satisfy every constraint."""
    best = np.full(budget, np.inf)
    for row in feasible(rows):
        best[row["order"] - 1] = row["n_tau_s_m3"]
    return np.minimum.accumulate(best)


def direct() -> Plasma:
    """The constrained search in cf.energy.hot, used as the reference."""
    return optimize(gain=1.0, limits=Limits(fast_ratio=1.0))


def _write(path: Path, rows: list[dict], digits: int) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            text = {k: f"{v:.{digits}g}" if isinstance(v, float) else v for k, v in row.items()}
            writer.writerow(text)


def _read(path: Path) -> list[dict]:
    words = ("method", "source")
    whole = ("seed", "order", "cost", "learner_failures")
    with path.open(newline="") as handle:
        return [
            {k: v if k in words else int(v) if k in whole else float(v) for k, v in row.items()}
            for row in csv.DictReader(handle)
        ]


def _run(method, seed, budget, directory, binary, timeout) -> Path:
    """Run one search, or keep the finished one already in the directory."""
    path = Path(directory) / f"{method}-{seed}.csv"
    if path.exists() and len(_read(path)) == budget:
        return path
    learner = None
    if method == "learn":
        learner = Kamotsu(binary, Path(directory) / f"learner-{seed}", timeout=timeout)
    rows = search(method, seed, budget, learner)
    partial_path = path.with_suffix(".part")
    _write(partial_path, rows, 17)
    partial_path.replace(path)
    return path


def summarize(runs: list[list[dict]], least: float) -> list[dict]:
    """The best feasible state of every run."""
    out = []
    for rows in runs:
        best = min(feasible(rows), key=lambda r: r["n_tau_s_m3"], default=None)
        row = {"method": rows[0]["method"], "seed": rows[0]["seed"], "scored": len(rows)}
        row |= {"learner_failures": rows[0]["learner_failures"]}
        if best:
            row |= {"over_direct": best["n_tau_s_m3"] / least}
            row |= {k: best[k] for k in ("n_tau_s_m3", "source", "order", *NAMES)}
        out.append(row)
    return out


def figure(runs: list[list[dict]], least: float, path: Path) -> None:
    import matplotlib as mpl
    from matplotlib.figure import Figure

    from ..path_figure import BLUE, GRID, INK, MUTED, ORANGE

    looks = {
        "learn": (ORANGE, "Makoto Learn"),
        "quadratic": (BLUE, "Quadratic fit"),
        "random": (MUTED, "Random steps"),
    }
    budget = len(runs[0])
    style = {"font.size": 11, "axes.edgecolor": GRID, "text.color": INK}
    style |= {"axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED}
    with mpl.rc_context(style):
        fig = Figure(figsize=(12, 5.4), facecolor="white")
        fig.text(0.05, 0.92, "Every search reaches gain 1 in the model", weight="bold", size=19)
        fig.text(
            0.05,
            0.855,
            "Least density × confinement time found so far, as a multiple of the direct optimum. "
            "Thin lines are single runs, thick lines are medians.",
            color=MUTED,
        )
        order = np.arange(1, budget + 1)
        axes = [fig.add_axes([0.05 + 0.32 * i, 0.13, 0.285, 0.60]) for i in range(len(looks))]
        for ax, (method, (color, label)) in zip(axes, looks.items(), strict=True):
            lines = [progress(r, budget) / least for r in runs if r[0]["method"] == method]
            ax.set_title(label, loc="left", weight="bold", size=12.5, pad=10)
            ax.axhline(1, color=INK, lw=1.2, ls=(0, (5, 3)))
            ax.axvspan(1, INITIAL, color="#f3f6f8", lw=0)
            for line in lines:
                ax.plot(order, line, color=color, lw=1, alpha=0.4)
            if lines:
                middle = np.median(lines, axis=0)
                ax.plot(order, middle, color=color, lw=2.6)
                ax.set_title(f"median ends at {middle[-1]:.2f}", loc="right", size=11, pad=10)
            ax.set(xlim=(1, budget), ylim=(0.9, 4), yscale="log", xlabel="States scored")
            ax.set_yticks([1, 1.5, 2, 3, 4], ["1", "1.5", "2", "3", "4"])
            ax.minorticks_off()
            ax.grid(axis="y", color=GRID, lw=0.8)
            ax.spines[["top", "right", "left"]].set_visible(False)
            ax.tick_params(length=0, pad=6)
            ax.set_axisbelow(True)
        axes[0].text(INITIAL / 2, 0.94, "same start", ha="center", color=MUTED, size=9.5)
        axes[0].text(budget, 0.94, "direct optimum", ha="right", color=INK, size=9.5)
        fig.savefig(path, dpi=150)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True, help="directory for tables and figure")
    parser.add_argument("--run", type=Path, default=Path("run/plasma_search"), help="saved runs")
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=list(METHODS))
    parser.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3, 4, 5, 6], metavar="N")
    parser.add_argument("--budget", type=int, default=BUDGET, help="states scored per run")
    parser.add_argument("--jobs", type=int, default=2, help="searches at a time")
    parser.add_argument("--timeout", type=float, default=60, help="seconds per learner call")
    parser.add_argument("--kamotsu", help="learner binary (default: CF_KAMOTSU, then PATH)")
    args = parser.parse_args(argv)
    if args.budget < INITIAL:
        parser.error(f"use a budget of at least {INITIAL}")
    try:
        binary = find_binary(args.kamotsu) if "learn" in args.methods else None
    except LearnError as error:
        parser.error(str(error))
    args.run.mkdir(parents=True, exist_ok=True)
    args.out.mkdir(parents=True, exist_ok=True)
    jobs = [(m, s) for s in dict.fromkeys(args.seeds) for m in dict.fromkeys(args.methods)]
    paths = {}
    with ProcessPoolExecutor(args.jobs) as pool:
        pending = {
            pool.submit(_run, m, s, args.budget, args.run, binary, args.timeout): (m, s)
            for m, s in jobs
        }
        for job in as_completed(pending):
            paths[pending[job]] = job.result()
            print("finished", *pending[job], flush=True)
    runs = [_read(paths[m, s]) for m, s in sorted(jobs, key=lambda j: (METHODS.index(j[0]), j[1]))]
    best = direct()
    least = best.n_tau_for_gain(1.0)
    _write(args.out / "states.csv", [row for rows in runs for row in rows], 6)
    summary = summarize(runs, least)
    reference = {"method": "direct", "over_direct": 1.0, "n_tau_s_m3": least}
    reference |= {name: getattr(best, name) for name in NAMES}
    fields = list(dict.fromkeys(k for row in [*summary, reference] for k in row))
    _write(
        args.out / "runs.csv", [{k: r.get(k, "") for k in fields} for r in [*summary, reference]], 6
    )
    figure(runs, least, args.out / "progress.png")
    print("wrote states.csv, runs.csv and progress.png", flush=True)


if __name__ == "__main__":
    main()
