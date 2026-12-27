"""Independent potential benchmark for one isolated D₂ molecule, v=J=0."""

from __future__ import annotations

import math

import numpy as np
from numpy.polynomial.polynomial import polyval
from scipy import constants as sc

from . import pair

_BOHR_A = sc.physical_constants["Bohr radius"][0] / sc.angstrom
_RY_EV = sc.Rydberg * sc.h * sc.c / sc.eV
_HE_SINGLET = -5.807448754068  # Ry
_HE_TRIPLET = -4.350458756473  # Ry
_DELTA = _HE_TRIPLET - _HE_SINGLET
_MEAN = (_HE_SINGLET + _HE_TRIPLET) / 2 + 2  # relative to H + H
_C6, _C8 = 12.99805341, 248.79816717


def _curves_ry(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean and triplet-minus-singlet gap for R in bohr.

    Olivares-Pilón & Turbiner, arXiv:1705.03608, Eqs. (57–58, 67–70).
    See docs/molecule.md for interpretation of the printed coefficients.
    """
    a1, a2, a5, a6 = 7557.03, 9880.74, -1330.003, 189.578
    numerator = polyval(r, [2, a1, a2, -14506.57, 5049.34, a5, a6, -_C6])
    denominator = r * polyval(
        r,
        [
            1,
            (a1 - _MEAN) / 2,
            (2 * a2 - a1 * _MEAN + _MEAN**2) / 4,
            8555.397,
            2636.858,
            6657.054,
            -9627.171,
            5257.291,
            -1025.438,
            -92.54939,
            -(_C8 + a5) / _C6,
            -a6 / _C6,
            1,
        ],
    )
    gap = (
        np.exp(-2 * r)
        * polyval(
            r,
            [
                _DELTA,
                258.9433,
                835.6547,
                -115.8885,
                1084.584,
                -301.2744,
                82.43842,
                -9.777265,
                3.612628,
            ],
        )
        / (polyval(r, [1, 258.9433 / _DELTA - 2, 91.55477, -21.42445]) + r**5.5)
    )
    return numerator / denominator, gap


def potential_ev(x_a: np.ndarray) -> np.ndarray:
    """Born–Oppenheimer singlet potential relative to separated atoms."""
    mean, gap = _curves_ry(x_a / _BOHR_A)
    return (mean - gap / 2) * _RY_EV


def benchmark(*, dx_a: float = 0.001) -> dict[str, float]:
    """Compare the D₂ ground-state contact to Koonin & Nauenberg (1989)."""
    if not math.isfinite(dx_a) or not 0.0001 <= dx_a <= 0.005:
        raise ValueError("dx_a must be in [0.0001, 0.005]")
    # Distance and mode energy specify only the box and seed grid.
    s = pair._states(potential_ev, 0.74, 0.38, 1, dx_a)
    energy = float(s.energies_ev[0])
    radius = 2e-4 * _BOHR_A
    log_u = pair._regular_log_solution(potential_ev, energy, np.array([radius]), dx_a)[0]
    log_ratio = float(log_u) - math.log(radius)  # relative to u'(0)=1
    log_point = float(s.log10_rates[0])
    log_finite = log_point + 2 * log_ratio / math.log(10)
    log_kn = log_finite + math.log10(1.5e8 / pair.CONTACT_A3_S)
    return {
        "dx_a": dx_a,
        "ground_energy_ev": energy,
        "log10_point_rate_s": log_point,
        "radius_fm": radius * 1e5,
        "log10_finite_radius_rate_s": log_finite,
        "log10_matched_convention_rate_s": log_kn,
        "reference_rate_s": 3e-64,
        "ratio_to_reference": 10**log_kn / 3e-64,
    }
