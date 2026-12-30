"""An integer grid of settings. The learner reads integers only."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.stats import qmc

# Grid steps per physical unit. Every method searches this same grid.
STEPS = {
    "distance_a": 1000,
    "quantum_mev": 10,
    "screening_a": 1000,
    "coupling": 1000,
    "phase_deg": 1,
    "temperature_k": 1,
    "detuning": 1000,
}
NAMES = tuple(STEPS)
_SCALE = np.array(list(STEPS.values()))
# Assumed search ranges. The nearest pair in cf's original crystal set is 2.195 Å
# apart. Seven crystals in cf.hydrides have pairs closer than 1.6 Å, which these
# ranges leave out.
DEFAULT_BOUNDS = {
    "distance_a": (1.6, 2.9),
    "quantum_mev": (25.0, 160.0),
    "screening_a": (0.2, 0.6),
    "coupling": (0.001, 0.25),
    "phase_deg": (0.0, 359.0),
    "temperature_k": (1.0, 600.0),
    "detuning": (-0.3, 0.3),
}


def encode(values):
    """Grid point of a mapping of physical values."""
    return tuple(round(float(values[name]) * STEPS[name]) for name in NAMES)


def decode(point):
    return {name: int(v) / STEPS[name] for name, v in zip(NAMES, point, strict=True)}


@dataclass(frozen=True)
class Box:
    """Inclusive integer bounds."""

    low: tuple[int, ...]
    high: tuple[int, ...]

    def __post_init__(self):
        if any(a >= b for a, b in zip(self.low, self.high, strict=True)):
            raise ValueError("each lower bound must be at least one grid step below the upper")

    @classmethod
    def physical(cls, bounds=None):
        """Default ranges, with any named range replaced."""
        bounds = dict(bounds or {})
        if unknown := bounds.keys() - STEPS.keys():
            raise ValueError(f"unknown setting {sorted(unknown)}. Choose from {list(NAMES)}")
        for name, pair in bounds.items():
            if len(pair) != 2 or not all(math.isfinite(float(v)) for v in pair):
                raise ValueError(f"{name} needs a finite [low, high] pair")
        bounds = DEFAULT_BOUNDS | bounds
        return cls(*(encode({n: bounds[n][side] for n in NAMES}) for side in (0, 1)))

    @property
    def width(self):
        return np.subtract(self.high, self.low)

    def point(self, unit):
        """Nearest grid point to unit-cube coordinates."""
        unit = np.clip(unit, 0, 1)
        return tuple(int(v) for v in np.rint(self.low + unit * self.width))

    def unit(self, points):
        return (np.asarray(points, float) - self.low) / self.width

    def around(self, center, fraction):
        """The part of this box within `fraction` of its width, centered on a point."""
        if fraction >= 1:
            return self
        half = np.maximum(1, np.rint(self.width * fraction / 2)).astype(int)
        low = np.maximum(self.low, np.subtract(center, half))
        high = np.minimum(self.high, np.add(center, half))
        return Box(tuple(map(int, low)), tuple(map(int, high)))

    def random(self, rng, count=None):
        shape = len(self.low) if count is None else (count, len(self.low))
        points = rng.integers(self.low, self.high, size=shape, endpoint=True)
        return tuple(map(int, points)) if count is None else points

    def sobol(self, count, seed):
        """The first `count` points of a scrambled Sobol sequence."""
        sampler = qmc.Sobol(len(self.low), seed=seed)
        # Drawing a power of two avoids SciPy's balance warning. The prefix is unchanged.
        unit = sampler.random(2 ** math.ceil(math.log2(max(count, 1))))
        return [self.point(u) for u in unit[:count]]


def read_bounds(text):
    """Parse a JSON object, or the path of a file that contains one."""
    if not text:
        return Box.physical()
    data = json.loads(text if text.lstrip().startswith("{") else Path(text).read_text("utf-8"))
    if not isinstance(data, dict):
        raise ValueError("bounds must be a JSON object of name: [low, high]")
    return Box.physical(data)
