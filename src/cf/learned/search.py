"""Search methods that spend the same number of cf evaluations.

Every method starts from the same Sobol design for a given seed. Only distinct
grid points count as evaluations. A failed calculation still uses one.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, minimize

from .makoto import Kamotsu, LearnError
from .proposers import ARCHITECTURES, Learner, Quadratic
from .space import NAMES, decode, encode
from .store import append_rows, read_rows

WIDTHS = (1.0, 0.5, 0.25, 0.125)  # box sizes searched each round, one proposal per box
FAILED = -200.0  # log10 value shown to SciPy for a failure, below any calculated gain
METHODS = ("learn", "quadratic", "boxes", "sobol", "evolution", "cobyqa")
TRACE = (
    *("method", "seed", "evaluation", "round", "source", "architecture", "width", "predicted"),
    *NAMES,
    *("status", "gain", "gross_gain"),
)
FITS = (
    *("method", "seed", "round", "architecture", "rows", "status", "max_error", "chosen"),
    *("holdout_error", "proposal_error"),
)


class _Spent(Exception):
    """The evaluation budget is used up."""


class Run:
    """The ordered evaluations of one method and seed, saved after every batch."""

    def __init__(self, method, seed, budget, store, path):
        self.method, self.seed, self.budget = method, seed, budget
        self.store, self.path = store, Path(path)
        self.saved = [r for r in read_rows(path) if (r["method"], int(r["seed"])) == (method, seed)]
        self.points, self.scores, self.rounds = [], [], []

    @property
    def left(self):
        return self.budget - len(self.points)

    def adopt(self):
        """Continue from saved evaluations instead of proposing them again."""
        rows = self.saved[: self.budget]
        self.points = [encode(r) for r in rows]
        self.scores = self.store(self.points)
        self.rounds = [int(r["round"]) for r in rows]

    def evaluate(self, points, *, round_=0, source="", notes=None):
        """Score new points up to the budget and return how many were used."""
        known, batch, details = set(self.points), [], []
        for i, point in enumerate(points):
            point = tuple(map(int, point))
            if point not in known and len(batch) < self.left:
                known.add(point)
                batch.append(point)
                details.append(notes[i] if notes else {})
        rows = []
        for point, score, note in zip(batch, self.store(batch), details, strict=True):
            self.points.append(point)
            self.scores.append(score)
            self.rounds.append(round_)
            n = len(self.points)
            row = dict.fromkeys(TRACE, "") | {"source": source} | note | decode(point)
            row |= {"method": self.method, "seed": self.seed, "evaluation": n, "round": round_}
            row |= {"status": score.status, "gain": score.gain, "gross_gain": score.gross_gain}
            if n > len(self.saved):
                rows.append(row)
            elif encode(self.saved[n - 1]) != point:
                raise RuntimeError(
                    f"{self.path} holds a different {self.method} run. Use a new directory"
                )
        if rows:
            append_rows(self.path, TRACE, rows)
        return len(batch)

    def valid(self):
        good = [(p, s.gain) for p, s in zip(self.points, self.scores, strict=True) if s.ok]
        return [p for p, _ in good], [g for _, g in good]

    def best(self):
        points, gains = self.valid()
        return max(zip(gains, points, strict=True), default=(None, None))


def surrogate(run, box, proposer, fits_path=None):
    """One proposal from each of four boxes around the best point, then repeat.

    With no proposer the points are uniform random draws from the same boxes. That
    control shows what the shrinking boxes achieve without any model.
    """
    while run.left:
        round_ = run.rounds[-1] + 1
        rng = np.random.default_rng((run.seed, round_))
        points, gains = run.valid()
        fitted = bool(proposer and len(points) >= 2 and proposer.fit(points, gains))
        center = run.best()[1]
        proposals, notes = [], []
        for width in WIDTHS[: run.left]:
            part = box.around(center, width) if center else box
            point, note = None, {"source": "random", "width": width}
            if fitted:
                note["architecture"] = proposer.chosen
                try:
                    point, predicted = proposer.minimize(part)
                    note |= {"source": "model", "predicted": predicted}
                except LearnError:
                    note["source"] = "fallback"  # the minimizer itself failed
            if point is None or point in run.points or point in proposals:
                # The model repeats itself. Look nearby instead of paying twice.
                if point is not None:
                    note |= {"source": "random", "predicted": ""}
                for attempt in range(2000):
                    # A very small part can be used up, so finish in the whole box.
                    point = (part if attempt < 1000 else box).random(rng)
                    if point not in run.points and point not in proposals:
                        break
                else:
                    raise ValueError("no unused settings left. Widen the bounds")
            proposals.append(point)
            notes.append(note)
        forecast = proposer.forecast(proposals) if fitted else {}
        if chosen := forecast.get(getattr(proposer, "chosen", None)):
            for note, value in zip(notes, chosen, strict=True):
                note["predicted"] = value
        run.evaluate(proposals, round_=round_, notes=notes)
        if fitted:
            proposer.observe(forecast, [s.gain for s in run.scores[-len(proposals) :]])
        if proposer and proposer.log:
            common = {"method": run.method, "seed": run.seed, "round": round_}
            append_rows(fits_path, FITS, [common | row for row in proposer.log])


def _scipy_objective(run, box):
    """Negative log10 gain in unit-cube coordinates, for one or many columns."""

    def value(point):
        score = run.scores[run.points.index(point)]
        return -score.gain if score.ok else -FAILED

    def objective(x):
        units = np.atleast_2d(np.asarray(x).T)
        points = [box.point(u) for u in units]
        run.evaluate(points, round_=run.rounds[-1] + 1, source="scipy")
        if any(p not in run.points for p in points) or not run.left:
            raise _Spent
        values = np.array([value(p) for p in points])
        return values if np.ndim(x) == 2 else float(values[0])

    return objective


def evolution(run, box):
    """SciPy differential evolution whose first population is the shared design."""
    limits = [(0.0, 1.0)] * len(box.low)
    differential_evolution(
        _scipy_objective(run, box),
        limits,
        init=box.unit(run.points),
        rng=run.seed,
        maxiter=10_000,
        tol=0,
        polish=False,
        updating="deferred",
        vectorized=True,
    )


def cobyqa(run, box):
    """SciPy COBYQA from the best initial point, restarted from the next best."""
    objective = _scipy_objective(run, box)
    points, gains = run.valid()
    for i in np.argsort(gains)[::-1]:
        minimize(
            objective,
            box.unit(points[i]),
            method="COBYQA",
            bounds=[(0.0, 1.0)] * len(box.low),
            options={"initial_tr_radius": 0.25, "final_tr_radius": 0.005, "maxfev": 10_000},
        )


def run_method(
    method, seed, budget, initial, box, store, directory, kamotsu=None, architectures=ARCHITECTURES
):
    """Run or resume one method. Returns the finished evaluations."""
    directory = Path(directory)
    run = Run(method, seed, budget, store, directory / "trace.csv")
    if method in ("learn", "quadratic", "boxes") and len(run.saved) >= initial:
        run.adopt()
    else:
        run.evaluate(box.sobol(initial, seed), source="initial")
    if not run.left:
        return run
    if method == "sobol":
        run.evaluate(box.sobol(budget, seed), round_=1, source="sobol")
    elif method in ("evolution", "cobyqa"):
        try:
            (evolution if method == "evolution" else cobyqa)(run, box)
        except _Spent:
            pass
    else:
        proposer, fits = None, directory / "fits.csv"
        if method == "learn":
            if not isinstance(kamotsu, Kamotsu):
                raise LearnError("the learn method needs a kamotsu binary")
            history = [r for r in read_rows(fits) if int(r["seed"]) == seed]
            proposer = Learner(kamotsu, architectures, history)
        elif method == "quadratic":
            proposer = Quadratic(box)
        surrogate(run, box, proposer, fits)
    return run
