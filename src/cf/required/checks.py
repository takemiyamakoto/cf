"""A second solver for single levels, sharing no numerical method with cf.pair.

cf.pair works on a uniform grid and replaces the inner tail with a Numerov
solution on a logarithmic grid. This module integrates the same equation from
the origin outward and from far away inward with an adaptive Runge-Kutta
method, and finds the energy at which the two halves join.
"""

from __future__ import annotations

import math
from collections.abc import Callable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .. import pair
from .model import Well

_ORIGIN_A = 1e-7
_SETTINGS = {"method": "DOP853", "rtol": 1e-11, "atol": 1e-300}


def potential(well: Well) -> Callable[[float], float]:
    """The formula in docs/pair.md, written out separately from pair._trap."""
    d, length = well.distance_a, well.screening_a
    spring = (well.quantum_mev / 1000) ** 2 / (4 * pair._KINETIC)
    if not length:
        return lambda r: spring * (r - d) ** 2

    def y(r):
        return pair._COULOMB * math.exp(-r / length) / r

    k = 1 / length
    first = -y(d) * (1 / d + k)
    second = y(d) * (2 / d**2 + 2 * k / d + k**2)

    def v(r):
        x = r - d
        if x >= 0:
            return spring * x * x
        return spring * x * x + y(r) - y(d) - first * x - second * x * x / 2

    return v


def _integrate(v, energy, start, state, stops):
    def rhs(r, state):
        u, slope, _ = state
        return slope, (v(r) - energy) / pair._KINETIC * u, u * u

    for stop in stops:
        run = solve_ivp(rhs, (start, stop), state, **_SETTINGS)
        if not run.success:
            raise ArithmeticError(run.message)
        start, state = stop, run.y[:, -1]
    return state


def shoot(well: Well, s: pair.Spectrum, level: int = 0) -> tuple[float, float]:
    """Energy in eV and log10 rate in s^-1 of one level.

    The pair solution s supplies a starting guess for the energy and a point
    where the two halves should meet. Neither affects the converged result.
    """
    v = potential(well)
    d, guess = well.distance_a, float(s.energies_ev[level])
    meet = float(s.x_a[int(np.argmax(abs(s.psi[level])))])
    end = float(s.x_a[-1])
    c = pair._COULOMB / pair._KINETIC if well.screening_a else 0.0
    r = _ORIGIN_A
    # Regular solution with unit slope at the origin, and its integrated square.
    begin = (r * (1 + c * r / 2 + (c * r) ** 2 / 12), 1 + c * r + (c * r) ** 2 / 4, r**3 / 3)
    outward = [d, meet] if d < meet else [meet]
    inward = [d, meet] if d > meet else [meet]

    def halves(energy):
        decay = math.sqrt((v(end) - energy) / pair._KINETIC)
        out = _integrate(v, energy, r, begin, outward)
        back = _integrate(v, energy, end, (1e-30, -1e-30 * decay, -1e-60 / (2 * decay)), inward)
        return out, back

    def mismatch(energy):
        (u, du, _), (w, dw, _) = halves(energy)
        return (du * w - u * dw) / (math.hypot(u, du) * math.hypot(w, dw))

    step = 0.02 * float(s.energies_ev[1] - s.energies_ev[0])
    energy = brentq(mismatch, guess - step, guess + step, xtol=1e-13, rtol=1e-14)
    (u, _, inside), (w, _, outside) = halves(energy)
    norm = inside - outside * (u / w) ** 2  # the inward integral runs backwards
    return energy, math.log10(pair.CONTACT_A3_S / (4 * math.pi * norm))
