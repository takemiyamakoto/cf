"""Cross-validation and a ground-state tunneling diagnostic for a D–D path."""

from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq
from scipy.special import roots_legendre

from . import pair
from .nonlinear import C, Surface


def action(potential, energy, knots, *, order=48):
    """WKB probability exponent in decades, integrated inward from the first turn.

    Substitute r=t² to remove the point-charge singularity. Split at matching
    points and handle the last square root using a second quadratic map.
    This diagnostic never enters the rate or energy budget.
    """
    probe = np.linspace(0.001, potential.reference + 0.36, 4000)
    hit = np.flatnonzero(potential(probe) < energy)
    if not len(hit) or hit[0] == 0:
        raise ArithmeticError("ground-state inner turning point not bracketed")
    i = hit[0]
    turn = brentq(lambda x: float(potential(x)) - energy, probe[i - 1], probe[i])
    stops = np.unique([0.0, *[r for r in knots if 0 < r < turn], turn])
    x, w = roots_legendre(order)
    z = (x + 1) / 2
    lower, upper = np.sqrt(stops[:-1, None]), np.sqrt(stops[1:, None])
    t = upper - (upper - lower) * (1 - z) ** 2
    dt = (upper - lower) * 2 * (1 - z)
    density = 2 * t * np.sqrt(np.maximum(potential(t * t) - energy, 0.0) / pair._KINETIC)
    decades = (density * dt) @ w / math.log(10)
    return turn, stops[1:], decades


def summarize(points, ground_ev):
    """Independent force interpolation checks and contribution of the inner wall."""
    head = points[0]
    data = dict(material=head["material"], reference_a=head["reference_a"], points=points)
    path = Surface(data)
    r, e, g = np.array(sorted((p["r_a"], p["delta_ev"], p["gradient_ev_a"]) for p in points)).T
    w = e - C / r
    slope = g + C / r**2
    errors = []
    for i in range(1, len(r) - 1):
        mask = np.arange(len(r)) != i
        fit = CubicHermiteSpline(r[mask], w[mask], slope[mask])
        errors.append(abs(fit(r[i]) - w[i]))
    turn, stops, decades = action(path, ground_ev, r)
    inner = float(decades[stops <= path.inner].sum())
    return dict(
        **{k: head[k] for k in ("material", "strain", "bond", "mesh", "reference_a")},
        ground_ev=ground_ev,
        inner_turn_a=turn,
        delta_110_ev=float(path(1.10)),
        delta_060_ev=float(path(0.60)),
        delta_020_ev=float(path(0.20)),
        bare_020_ev=float(C * (1 / 0.20 - 1 / head["reference_a"])),
        holdout_max_ev=float(max(errors)),
        holdout_worst_a=r[1:-1][int(np.argmax(errors))],
        holdout_median_ev=float(np.median(errors)),
        ground_action_decades=float(decades.sum()),
        below_020_decades=inner,
        below_020_fraction=inner / float(decades.sum()),
    )
