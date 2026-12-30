"""Models that propose the next setting inside a box.

`Learner` and `Quadratic` are used by the same outer loop, so a comparison between
them measures the model and its minimizer, not the loop around them.
"""

from __future__ import annotations

import numpy as np

from .makoto import COST_SCALE, LearnError

ARCHITECTURES = ("affine", "relu", "polynomial")
RECENT = 2  # rounds of real proposals used to choose an architecture


def to_cost(gain):
    return round(-COST_SCALE * float(gain))


class Learner:
    """Fit several architectures and trust the one that predicted best recently.

    Each round every fitted function predicts the new proposals before cf scores
    them. That error costs no extra cf evaluation, and it is measured on settings
    the function had not seen. The first architecture is used until errors exist.
    """

    name = "learn"

    def __init__(self, kamotsu, architectures=ARCHITECTURES, history=()):
        self.kamotsu, self.architectures = kamotsu, tuple(architectures)
        self.errors = {a: [] for a in self.architectures}
        for row in history:
            if row["architecture"] in self.errors and row["proposal_error"] != "":
                self.errors[row["architecture"]].append(float(row["proposal_error"]))
        self.fits, self.log, self.chosen = {}, [], None

    def recent_error(self, architecture):
        recent = self.errors[architecture][-RECENT:]
        return sum(recent) / len(recent) if recent else None

    def fit(self, points, gains):
        self.fits, self.log, self.chosen = {}, [], None
        costs = [to_cost(g) for g in gains]
        for architecture in self.architectures:
            row = {
                "architecture": architecture,
                "rows": len(points),
                "status": "ok",
                "max_error": "",
                "holdout_error": "",
                "chosen": False,
                "proposal_error": "",
            }
            try:
                fit = self.kamotsu.fit(architecture, points, costs)
                self.fits[architecture] = fit
                row["max_error"] = fit.max_error / COST_SCALE
                held_out = fit.holdout_error
                row["holdout_error"] = "none" if held_out is None else held_out / COST_SCALE
            except LearnError as error:
                row["status"] = " ".join(str(error).split())[:200]
            self.log.append(row)
        if not self.fits:
            return False
        known = {a: e for a in self.fits if (e := self.recent_error(a)) is not None}
        self.chosen = min(known, key=known.get) if known else next(iter(self.fits))
        for row in self.log:
            row["chosen"] = row["architecture"] == self.chosen
        return True

    def predict(self, points, architecture=None):
        costs = self.kamotsu.predict(self.fits[architecture or self.chosen], points)
        return [-c / COST_SCALE for c in costs]

    def minimize(self, box):
        point, cost = self.kamotsu.minimize(self.fits[self.chosen], box)
        return point, -cost / COST_SCALE

    def forecast(self, points):
        """Predictions of every fitted architecture, made before cf scores the points."""
        found = {}
        for architecture in self.fits:
            try:
                found[architecture] = self.predict(points, architecture)
            except LearnError:
                continue
        return found

    def observe(self, forecast, gains):
        """Record the mean absolute error on the round's valid proposals."""
        valid = [i for i, g in enumerate(gains) if g is not None]
        for row in self.log:
            guesses = forecast.get(row["architecture"])
            if guesses and valid:
                error = sum(abs(guesses[i] - gains[i]) for i in valid) / len(valid)
                row["proposal_error"] = error
                self.errors[row["architecture"]].append(error)


class Quadratic:
    """Ridge regression on all squares and products, penalty by leave-one-out error."""

    name = "quadratic"
    chosen = "quadratic"
    penalties = np.logspace(-6, 2, 17)

    def __init__(self, box):
        self.box, self.log = box, []

    def _features(self, points):
        z = 2 * self.box.unit(points) - 1
        pairs = np.triu_indices(z.shape[1])
        return np.hstack([z, z[:, pairs[0]] * z[:, pairs[1]]])

    def fit(self, points, gains):
        x, y = self._features(points), np.asarray(gains, float)
        self.center, self.mean = x.mean(axis=0), y.mean()
        u, s, vt = np.linalg.svd(x - self.center, full_matrices=False)
        target = u.T @ (y - self.mean)
        best = np.inf
        for penalty in self.penalties * len(y):
            shrink = s**2 / (s**2 + penalty)
            residual = y - self.mean - u @ (shrink * target)
            leverage = 1 / len(y) + (u**2) @ shrink
            error = np.mean((residual / np.maximum(1 - leverage, 1e-9)) ** 2)
            if error < best:
                best = error
                self.weights = vt.T @ (s / (s**2 + penalty) * target)
        return True

    def predict(self, points):
        return list(self.mean + (self._features(points) - self.center) @ self.weights)

    def minimize(self, box):
        """Best predicted gain: many starts, then exact moves along each coordinate."""
        points = box.random(np.random.default_rng(0), 4096)
        points = points[np.argsort(self.predict(points))[::-1][:16]]
        for _ in range(20):
            before = points.copy()
            for j in range(points.shape[1]):
                points = self._line(points, j, box)
            if np.array_equal(points, before):
                break
        gains = self.predict(points)
        i = int(np.argmax(gains))
        return tuple(map(int, points[i])), float(gains[i])

    def _line(self, points, j, box):
        # A parabola is known exactly from three points on the line.
        low, high = box.low[j], box.high[j]
        middle = (low + high) / 2
        trial = np.repeat(points[None].astype(float), 3, axis=0)
        trial[:, :, j] = np.array([low, middle, high])[:, None]
        a, b, c = (np.array(self.predict(t)) for t in trial)
        half = (high - low) / 2
        curve, slope = (a + c - 2 * b) / 2, (c - a) / 2
        with np.errstate(divide="ignore", invalid="ignore"):
            vertex = np.where(curve < 0, middle - half * slope / (2 * curve), low)
        vertex = np.rint(np.clip(vertex, low, high))
        options = np.stack([np.full(len(points), low), np.full(len(points), high), vertex])
        trial[:, :, j] = options
        values = np.array([self.predict(t) for t in trial])
        result = points.copy()
        result[:, j] = options[values.argmax(axis=0), np.arange(len(points))]
        return result

    def forecast(self, points):
        return {self.chosen: list(map(float, self.predict(points)))}

    def observe(self, forecast, gains):
        pass
