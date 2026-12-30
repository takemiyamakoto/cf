"""Held-out accuracy of the models, and numerical checks of the best settings."""

from __future__ import annotations

import math
import time

import numpy as np

from .makoto import COST_SCALE, LearnError
from .proposers import Quadratic, to_cost
from .score import score
from .space import NAMES, decode

HELD_OUT = 64
HELD_OUT_SEED = 20_000  # not a search seed
# Finer settings for repeating a winning point: more states, smaller steps, finer mesh.
REFINED = {"levels": (64, 96), "cycle_steps": (160, 320, 640), "dx_a": 0.002}


def held_out_points(box):
    return box.sobol(HELD_OUT, HELD_OUT_SEED)


def _errors(guesses, truth):
    error = np.abs(np.subtract(guesses, truth))
    return {"mean_error": float(error.mean()), "max_error": float(error.max())}


def accuracy(points, gains, test_points, truth, box, kamotsu=None, architectures=()):
    """Errors in decades on settings that no model was fitted to."""
    rows = [{"model": "mean", "status": "ok"} | _errors([np.mean(gains)] * len(truth), truth)]
    quadratic = Quadratic(box)
    quadratic.fit(points, gains)
    rows.append(
        {"model": "quadratic", "status": "ok"} | _errors(quadratic.predict(test_points), truth)
    )
    for architecture in architectures if kamotsu else ():
        start = time.perf_counter()
        row = {"model": f"learn {architecture}", "status": "ok"}
        try:
            fit = kamotsu.fit(architecture, points, [to_cost(g) for g in gains])
            costs = kamotsu.predict(fit, test_points)
            row |= _errors([-c / COST_SCALE for c in costs], truth)
        except LearnError as error:
            row["status"] = " ".join(str(error).split())[:200]
        rows.append(row | {"seconds": round(time.perf_counter() - start, 2)})
    return rows


def refine(point, original):
    """Repeat one score with finer numerics and report the change."""
    finer = score(point, **REFINED)
    both = original.ok and finer.ok
    return decode(point) | {
        "gain": original.gain,
        "gross_gain": original.gross_gain,
        "refined_status": finer.status,
        "refined_gain": finer.gain,
        "refined_gross_gain": finer.gross_gain,
        "change": finer.gain - original.gain if both else math.nan,
        "levels": original.levels,
        "refined_levels": finer.levels,
    }


def scan(point, box, count=9):
    """Points that move one setting across its range and hold the others fixed."""
    found = []
    for j, name in enumerate(NAMES):
        for value in np.unique(np.linspace(box.low[j], box.high[j], count).round().astype(int)):
            found.append((name, (*point[:j], int(value), *point[j + 1 :])))
    return found
