"""Bare fusion cross sections, thermal reactivities and reaction energies.

Bosch & Hale, Nuclear Fusion 32, 611 (1992). Cross sections use Table IV
and, for D-T above 550 keV, Table VI. Energies are centre of mass in keV.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import constants as sc
from scipy.integrate import trapezoid

from .. import beam

KEV_J = 1e3 * sc.e
_MASS_KEV = {
    name: sc.physical_constants[f"{name} mass energy equivalent in MeV"][0] * 1e3
    for name in ("proton", "deuteron", "triton", "helion")
}


@dataclass(frozen=True)
class Fuel:
    """One reaction. charged_kev is the energy released in charged products."""

    name: str
    projectile: str
    target: str
    release_kev: float
    charged_kev: float
    limits_kev: tuple[float, float]

    @property
    def reduced_mass_kev(self) -> float:
        a, b = _MASS_KEV[self.projectile], _MASS_KEV[self.target]
        return a * b / (a + b)

    @property
    def cm_fraction(self) -> float:
        """Centre-of-mass energy per unit projectile energy, target at rest."""
        a, b = _MASS_KEV[self.projectile], _MASS_KEV[self.target]
        return b / (a + b)

    def cross_section_m2(self, energy_cm_kev: ArrayLike) -> NDArray:
        e = np.asarray(energy_cm_kev, dtype=float)
        low, high = self.limits_kev
        if not np.all(np.isfinite(e) & (e >= low) & (e <= high)):
            raise ValueError(f"{self.name} fit requires {low} to {high} keV")
        return _CROSS_SECTIONS[self.name](e)

    def reactivity_m3_s(self, temperature_kev: float) -> float:
        """Maxwellian average of sigma v for ions at one temperature."""
        if not np.isfinite(temperature_kev) or temperature_kev <= 0:
            raise ValueError("a positive finite temperature is required")
        low, high = self.limits_kev
        e = np.geomspace(low, min(high, 60 * temperature_kev + 100), 6000)
        mass = self.reduced_mass_kev * KEV_J / sc.c**2
        integrand = self.cross_section_m2(e) * e * np.exp(-e / temperature_kev)
        # Integrate in ln E. Every quantity inside the integral is in keV.
        total = trapezoid(integrand * e, np.log(e))
        return float(np.sqrt(8 * KEV_J / (np.pi * mass)) * temperature_kev**-1.5 * total)


def _dd(e):
    return np.add(*beam.cross_sections_m2(e))


def _pade(e, a, b):
    return np.polynomial.polynomial.polyval(e, a) / np.polynomial.polynomial.polyval(e, (1, *b))


def _dt(e):
    low = _pade(
        e,
        (6.927e4, 7.454e8, 2.050e6, 5.2002e4),
        (6.38e1, -9.95e-1, 6.981e-5, 1.728e-4),
    )
    high = _pade(e, (-1.4714e6,), (-8.4127e-3, 4.7983e-6, -1.0748e-9, 8.5184e-14))
    return 1e-31 * np.where(e <= 550, low, high) / (e * np.exp(34.3827 / np.sqrt(e)))


def _dhe3(e):
    s = _pade(e, (5.7501e6, 2.5226e3, 4.5566e1), (-3.1995e-3, -8.5530e-6, 5.9014e-8))
    return 1e-31 * s / (e * np.exp(68.7508 / np.sqrt(e)))


_CROSS_SECTIONS = {"D-D": _dd, "D-T": _dt, "D-3He": _dhe3}

# Equal D-D branches: 3.27 MeV (0.82 charged) and 4.03 MeV (all charged).
DD = Fuel("D-D", "deuteron", "deuteron", 3650.0, 2425.0, (0.5, 4900.0))
DT = Fuel("D-T", "deuteron", "triton", 17_590.0, 3_520.0, (0.5, 4700.0))
DHE3 = Fuel("D-3He", "deuteron", "helion", 18_350.0, 18_350.0, (0.3, 900.0))
