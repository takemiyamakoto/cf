"""How close is close enough, and what would a structure have to pay for it?

The energy of a D pair in a cell is written as the accurate D2 curve plus the difference
the surrounding structure makes. That difference comes from two calculations with the same
settings, so errors shared by the crystal and the molecule cancel.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from .. import molecule, pair

WELL_A = 0.7414  # equilibrium spacing of D2
WELL_EV = float(molecule.potential_ev(np.array([WELL_A]))[0])


def pair_energy(r, shift=0.0):
    """Energy in eV above the bottom of the free D2 curve, moved by a structure's shift."""
    return molecule.potential_ev(np.asarray(r, float)) - WELL_EV + shift


def turning_point(energy_ev: float, shift=0.0) -> float:
    """Smallest spacing in Å that a pair with this energy reaches without tunnelling."""
    return brentq(lambda r: float(pair_energy([r], shift)[0]) - energy_ev, 1e-4, WELL_A)


def log10_rate(energy_ev: float, shift=0.0, *, dx_a=0.001) -> float:
    """Fusions per second of one pair with energy_ev above the free D2 minimum.

    The regular solution is followed out of the Coulomb barrier to the turning point r.
    There the reduced wave is given its mean square value in a well as wide as r_well,
    which fixes the rate to within about a power of ten.
    """
    edge = turning_point(energy_ev, shift)
    log_u = pair._regular_log_solution(
        lambda r: pair_energy(r, shift), energy_ev, np.array([edge * (1 - 1e-9)]), dx_a
    )[0]
    log_contact = -2 * float(log_u) - math.log(4 * math.pi * WELL_A)
    return log_contact / math.log(10) + math.log10(pair.CONTACT_A3_S)


def energy_for_rate(rate_s: float, shift=0.0) -> float:
    """Energy per pair, above the free D2 minimum, that gives this fusion rate."""
    goal = math.log10(rate_s)
    return brentq(lambda e: log10_rate(e, shift) - goal, 0.05 + shift, 3000, xtol=1e-3)
