"""Steady power balance of a confined, beam-heated deuterium-tritium plasma.

One uniform plasma holds electrons at Te and thermal ions at Ti. Deuterons
injected at one energy slow down on both. Every power is divided by the square
of the electron density, so results depend on n tau and not on density. The
Coulomb logarithm is an input and carries the remaining weak dependence.
See docs/hot_dt.md for the equations, sources and limits.
"""

from __future__ import annotations

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, replace
from functools import cached_property, lru_cache
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy import constants as sc
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import erf

from .fuels import DT, KEV_J

_U = sc.atomic_mass
_ELECTRON_KEV = sc.m_e * sc.c**2 / KEV_J
MASS_U = {"D": 2.013553, "T": 3.015501, "He": 4.001506}
# Nuclear charge and mass. Helium is the ash and xenon serves a published check.
ELEMENTS = {
    "He": (2, 4.0026),
    "Ti": (22, 47.867),
    "Zr": (40, 91.224),
    "Pd": (46, 106.42),
    "Xe": (54, 131.293),
}

# Total radiation per ion and electron in 1e-33 W m^3, including lines. Read from
# the vector curves of Fig. 1 in Puetterich et al., Nucl. Fusion 59, 056013 (2019).
_COOLING_KEV = (1, 2, 3, 4, 5, 7, 10, 15, 20, 30, 50, 70, 100)
_COOLING = {
    "Ti": (10.6, 5.23, 5.58, 5.61, 5.28, 4.49, 3.65, 3.10, 2.88, 2.79, 2.96, 3.19, 3.54),
    "Zr": (46.4, 50.7, 49.6, 37.0, 26.1, 16.5, 12.6, 11.2, 11.2, 11.8, 12.9, 13.8, 14.8),
    "Mo": (62.1, 48.7, 51.8, 44.6, 33.8, 20.7, 14.9, 12.5, 12.2, 12.7, 14.0, 15.1, 16.4),
    "Ag": (171, 47.7, 49.8, 51.2, 48.5, 35.7, 23.9, 17.6, 15.8, 15.4, 16.7, 18.3, 20.3),
    "Xe": (185, 134, 52.5, 49.2, 50.2, 49.5, 40.5, 29.7, 25.0, 21.8, 21.8, 23.3, 25.8),
}


def bremsstrahlung_w_m3(te_kev: float) -> tuple[float, float]:
    """Electron-ion loss per Z^2 and electron-electron loss, both in W m^3.

    Thermal Born result with the relativistic terms that Rider (1997) uses, as
    tabulated in Fig. 1 of Xie, arXiv:2404.11540.
    """
    t = te_kev / _ELECTRON_KEV
    kramers = 32 * np.pi * sc.e**6 * np.sqrt(2 * np.pi * te_kev * KEV_J / (3 * sc.m_e))
    kramers /= 3 * (4 * np.pi * sc.epsilon_0) ** 3 * sc.h * sc.m_e * sc.c**3
    born = 2 * np.sqrt(3) / np.pi * kramers
    return born * (1 + 0.7936 * t + 1.874 * t**2), born * 3 / np.sqrt(2) * t


@dataclass(frozen=True)
class Impurity:
    """An impurity ion with density fraction n_z / n_e.

    bound counts electrons that stay on the ion. It sets the net charge used
    for neutrality, drag and exchange. lines selects the published total
    cooling rate. Without it the ion radiates only bremsstrahlung, at its net
    charge.
    """

    element: str
    fraction: float
    bound: int = 0
    lines: bool = False

    def __post_init__(self) -> None:
        if self.element not in ELEMENTS:
            raise ValueError(f"unknown element {self.element!r}")
        if not (np.isfinite(self.fraction) and 0 <= self.fraction < 1):
            raise ValueError("impurity fraction must be in [0, 1)")
        if not 0 <= self.bound < ELEMENTS[self.element][0]:
            raise ValueError("bound electrons must leave a positive ion")
        if self.lines and self.element == "He":
            raise ValueError("no line radiation table for helium")

    @property
    def charge(self) -> int:
        return ELEMENTS[self.element][0] - self.bound

    @property
    def mass_u(self) -> float:
        return ELEMENTS[self.element][1]

    def cooling_w_m3(self, te_kev: float) -> float:
        nuclear = ELEMENTS[self.element][0]
        ion = bremsstrahlung_w_m3(te_kev)[0]
        if not self.lines:
            return self.charge**2 * ion
        if not _COOLING_KEV[0] * (1 - 1e-9) <= te_kev <= _COOLING_KEV[-1] * (1 + 1e-9):
            raise ValueError("cooling rates cover 1 to 100 keV")
        x = np.log(te_kev)
        grid = np.log(_COOLING_KEV)

        def table(name: str) -> float:
            return float(np.interp(x, grid, np.log(_COOLING[name])))

        if self.element == "Pd":  # Not published. Interpolate between Z = 42 and 47.
            w = np.log(46 / 42) / np.log(47 / 42)
            value = (1 - w) * table("Mo") + w * table("Ag")
        else:
            value = table(self.element)
        # The published curves use nonrelativistic bremsstrahlung.
        t = te_kev / _ELECTRON_KEV
        correction = 1 - 1 / (1 + 0.7936 * t + 1.874 * t**2)
        return 1e-33 * float(np.exp(value)) + nuclear**2 * ion * correction


@lru_cache(maxsize=1)
def _reactivity_spline() -> CubicSpline:
    t = np.geomspace(0.5, 300, 160)
    return CubicSpline(np.log(t), np.log([DT.reactivity_m3_s(x) for x in t]))


def reactivity_m3_s(ti_kev: float) -> float:
    """Thermal D-T reactivity, interpolated from fuels for speed."""
    if not 0.5 <= ti_kev <= 300:
        raise ValueError("ion temperature must be 0.5 to 300 keV")
    return float(np.exp(_reactivity_spline()(np.log(ti_kev))))


_HERMITE = np.polynomial.hermite.hermgauss(24)


def beam_reactivity_m3_s(energy_kev: ArrayLike, ti_kev: float) -> NDArray:
    """Mean sigma v for deuterons of one speed among Maxwellian tritons."""
    e = np.atleast_1d(np.asarray(energy_kev, dtype=float))
    v = np.sqrt(2 * e * KEV_J / (MASS_U["D"] * _U))
    vt = np.sqrt(2 * ti_kev * KEV_J / (MASS_U["T"] * _U))
    node, weight = _HERMITE
    # The angular average gives an odd integrand in relative speed u.
    u = v[:, None] + vt * node
    reduced = MASS_U["D"] * MASS_U["T"] / (MASS_U["D"] + MASS_U["T"]) * _U
    cm = reduced * u**2 / 2 / KEV_J
    low, high = DT.limits_kev
    sigma = np.where(cm < low, 0, DT.cross_section_m2(np.clip(cm, low, high)))
    return (np.abs(u) * u * sigma) @ weight / (np.sqrt(np.pi) * v)


def energy_loss_kev_m3_s(
    energy_kev: ArrayLike,
    mass_u: float,
    charge: float,
    field_mass_u: ArrayLike,
    field_charge: ArrayLike,
    field_kev: ArrayLike,
    coulomb_log: ArrayLike,
) -> NDArray:
    """Mean energy loss rate of a test ion per unit density of one species.

    This is the full Maxwellian result. It tends to Spitzer drag on fast
    electrons and vanishes near the thermal energy 3 T / 2.
    """
    e = np.asarray(energy_kev, dtype=float)
    m, mf = mass_u * _U, np.asarray(field_mass_u) * _U
    v = np.sqrt(2 * e * KEV_J / m)
    x = mf * v**2 / (2 * field_kev * KEV_J)
    slope = 2 / np.sqrt(np.pi) * np.sqrt(x) * np.exp(-x)
    psi = erf(np.sqrt(x)) - slope
    rate = (charge * field_charge * sc.e**2 / (sc.epsilon_0 * m)) ** 2
    rate = rate * coulomb_log / (4 * np.pi * v**3)
    return 2 * e * rate * (m / mf * psi - slope)


@dataclass(frozen=True)
class Slowing:
    """Outcome for one injected ion. Energies are fractions of the initial energy."""

    n_time: float  # electron density times mean time spent fast, s/m^3
    to_electrons: float
    to_ions: float
    escaped: float
    stored_kev_s_m3: float  # n_e times the time integral of fast-ion energy
    reactions: float  # fusion probability per unit n_T / n_e


_ELECTRON_U = sc.m_e / _U
_HANDOFF = 2.0


def slow_down(
    energy_kev: float,
    mass_u: float,
    charge: int,
    te_kev: float,
    ti_kev: float,
    ions: tuple[tuple[float, float, float], ...],
    coulomb_log: float = 17.0,
    coulomb_log_ion: float | None = None,
    n_tau_fast: float = np.inf,
    fuse: bool = False,
    handoff: float = _HANDOFF,
    points: int = 97,
) -> Slowing:
    """Slow one ion on electrons and on ions given as (n / n_e, mass, charge).

    The ion joins the thermal population at handoff times the higher
    temperature and leaves its remaining energy there. n_tau_fast allows
    for random loss of fast ions.
    """
    end = handoff * max(te_kev, ti_kev)
    if energy_kev <= end:
        raise ValueError("injection energy must exceed the thermal handoff energy")
    e = np.geomspace(energy_kev, end, points)
    log_ion = coulomb_log if coulomb_log_ion is None else coulomb_log_ion
    fields = [(1.0, _ELECTRON_U, 1.0, te_kev, coulomb_log)]
    fields += [(n, m, z, ti_kev, log_ion) for n, m, z in ions]
    density, *field = np.array(fields).T
    rates = density * energy_loss_kev_m3_s(e[:, None], mass_u, charge, *field)
    electron, ion = rates[:, 0], rates[:, 1:].sum(axis=1)
    # Trapezoid rule on a uniform grid in -ln E.
    step = np.log(energy_kev / end) / (points - 1)
    weight = np.full(points, step)
    weight[[0, -1]] /= 2
    dt = e / (electron + ion)  # d(n t) / d(-ln E)
    n_time = step * (np.cumsum(dt) - (dt + dt[0]) / 2)
    alive = np.exp(-n_time / n_tau_fast)
    spent = weight * alive * dt
    # Scale the shares by the same rule applied to dE so that they sum to one.
    scale = (energy_kev - end) / (weight @ e) / energy_kev
    to_electrons, to_ions = scale * (spent @ electron), scale * (spent @ ion)
    left = alive[-1] * end / energy_kev
    return Slowing(
        float(spent.sum()),
        float(to_electrons),
        float(to_ions + left),
        float(1 - to_electrons - to_ions - left),
        float(spent @ e),
        float(spent @ beam_reactivity_m3_s(e, ti_kev)) if fuse else 0.0,
    )


@dataclass(frozen=True)
class Plasma:
    """A plasma state. Powers are in W m^3, meaning W/m^3 divided by n_e^2.

    beam_fraction is n_beam / n_e while slowing down. deuterium is the
    share of deuterons in the thermal fuel. Set beam_fraction to zero for a
    purely thermal plasma.
    """

    te_kev: float
    ti_kev: float
    beam_kev: float = 150.0
    beam_fraction: float = 0.0
    deuterium: float = 0.5
    impurities: tuple[Impurity, ...] = ()
    coulomb_log: float = 17.0
    coulomb_log_ion: float | None = None
    n_tau_fast: float = np.inf
    alpha_confined: float = 1.0
    radiation: float = 1.0

    def __post_init__(self) -> None:
        values = (self.te_kev, self.ti_kev, self.beam_kev, self.coulomb_log)
        if not all(np.isfinite(x) and x > 0 for x in values):
            raise ValueError("temperatures, beam energy and Coulomb log must be positive")
        for x in (self.beam_fraction, self.deuterium, self.alpha_confined):
            if not 0 <= x <= 1:
                raise ValueError("fractions must be in [0, 1]")
        if not self.n_tau_fast > 0 or not self.radiation >= 0:
            raise ValueError("fast-ion confinement must be positive and radiation nonnegative")
        if self.fuel <= 0:
            raise ValueError("no room for thermal fuel after beam ions and impurities")

    @property
    def fuel(self) -> float:
        """Thermal hydrogen density over n_e, from charge neutrality."""
        return 1 - self.beam_fraction - sum(i.charge * i.fraction for i in self.impurities)

    @property
    def n_d(self) -> float:
        return self.deuterium * self.fuel

    @property
    def n_t(self) -> float:
        return (1 - self.deuterium) * self.fuel

    @property
    def z_eff(self) -> float:
        return (
            self.beam_fraction + self.fuel + sum(i.charge**2 * i.fraction for i in self.impurities)
        )

    @property
    def thermal_kev(self) -> float:
        """Thermal energy per electron, 3/2 (T_e + sum of n_i T_i / n_e)."""
        return 1.5 * (self.te_kev + self.ion_count * self.ti_kev)

    @property
    def ion_count(self) -> float:
        return self.fuel + sum(i.fraction for i in self.impurities)

    @property
    def ions(self) -> tuple[tuple[float, float, float], ...]:
        fuel = ((self.n_d, MASS_U["D"], 1), (self.n_t, MASS_U["T"], 1))
        return fuel + tuple((i.fraction, i.mass_u, i.charge) for i in self.impurities)

    def _slow(self, energy, mass, charge, fuse=False) -> Slowing:
        return slow_down(
            energy,
            mass,
            charge,
            self.te_kev,
            self.ti_kev,
            self.ions,
            self.coulomb_log,
            self.coulomb_log_ion,
            self.n_tau_fast,
            fuse,
        )

    @cached_property
    def beam(self) -> Slowing:
        return self._slow(self.beam_kev, MASS_U["D"], 1, fuse=True)

    @cached_property
    def alpha(self) -> Slowing:
        return replace(self, n_tau_fast=np.inf)._slow(DT.charged_kev, MASS_U["He"], 2)

    @cached_property
    def source(self) -> float:
        """Beam deuterons per second per m^3, divided by n_e^2."""
        return self.beam_fraction / self.beam.n_time if self.beam_fraction else 0.0

    @cached_property
    def beam_power(self) -> float:
        return self.source * self.beam_kev * KEV_J

    @cached_property
    def beam_fusion(self) -> float:
        if not self.beam_fraction:
            return 0.0
        return self.source * self.n_t * self.beam.reactions * DT.release_kev * KEV_J

    @cached_property
    def thermal_fusion(self) -> float:
        return self.n_d * self.n_t * reactivity_m3_s(self.ti_kev) * DT.release_kev * KEV_J

    @property
    def fusion(self) -> float:
        return self.beam_fusion + self.thermal_fusion

    @property
    def alpha_power(self) -> float:
        return self.alpha_confined * self.fusion * DT.charged_kev / DT.release_kev

    @cached_property
    def radiated(self) -> float:
        ion, electron = bremsstrahlung_w_m3(self.te_kev)
        metal = sum(i.fraction * i.cooling_w_m3(self.te_kev) for i in self.impurities)
        return self.radiation * ((self.fuel + self.beam_fraction) * ion + electron + metal)

    @cached_property
    def exchange(self) -> float:
        """Collisional power from thermal ions to electrons."""
        rate = 0.0
        for n, mass, charge in self.ions:
            m = mass * _U
            speed = 2 * np.pi * KEV_J * (self.te_kev / sc.m_e + self.ti_kev / m)
            rate += n * charge**2 / (m * sc.m_e * speed**1.5)
        rate *= sc.e**4 * self.coulomb_log / sc.epsilon_0**2
        return rate * (self.ti_kev - self.te_kev) * KEV_J

    @property
    def beam_loss(self) -> float:
        return self.beam_power * self.beam.escaped if self.beam_fraction else 0.0

    def loss_rate(self, gain: float = 1.0) -> float:
        """Allowed transport rate 1 / (n_e tau_E) at a given gain, in m^3/s.

        Zero or negative means that no confinement time is long enough.
        """
        if not gain > 0:
            raise ValueError("gain must be positive")
        net = self.fusion / gain + self.alpha_power - self.radiated - self.beam_loss
        return net / (self.thermal_kev * KEV_J)

    def n_tau_for_gain(self, gain: float = 1.0) -> float:
        """n_e tau_E at which total input equals fusion power / gain."""
        rate = self.loss_rate(gain)
        return 1 / rate if rate > 0 else np.inf

    def auxiliary(self, n_tau: float) -> tuple[float, float]:
        """Extra heating of electrons and ions that holds both temperatures."""
        if not n_tau > 0:
            raise ValueError("n tau must be positive")
        return self._auxiliary(1 / n_tau)

    def _auxiliary(self, rate: float) -> tuple[float, float]:
        beam_e = beam_i = 0.0
        if self.beam_fraction:
            beam_e = self.beam_power * self.beam.to_electrons
            beam_i = self.beam_power * self.beam.to_ions
        lost_e = 1.5 * self.te_kev * KEV_J * rate
        lost_i = 1.5 * self.ion_count * self.ti_kev * KEV_J * rate
        alpha = self.alpha_power
        return (
            lost_e + self.radiated - self.exchange - beam_e - alpha * self.alpha.to_electrons,
            lost_i + self.exchange - beam_i - alpha * self.alpha.to_ions,
        )

    def gain(self, n_tau: float) -> float:
        """Fusion power over external heating. Infinite for a self-heated state."""
        needed = self.beam_power + sum(self.auxiliary(n_tau))
        return self.fusion / needed if needed > 0 else np.inf

    @property
    def fast_pressure_ratio(self) -> float:
        """Beam-ion energy over thermal energy."""
        if not self.beam_fraction:
            return 0.0
        return self.source * self.beam.stored_kev_s_m3 / self.thermal_kev


@dataclass(frozen=True)
class Limits:
    """Constraints on an optimized plasma.

    particle_ratio is the residence time of thermalized beam deuterium over
    tau_E. fast_ratio is the fast-ion confinement time over tau_E. An infinite
    fast_ratio means that beam ions always slow down fully.
    """

    particle_ratio: float = 1.0
    fast_ratio: float = np.inf
    beam_fraction: float = 0.9
    fast_pressure: float = np.inf
    beam_kev: tuple[float, float] = (30.0, 1000.0)
    te_kev: tuple[float, float] = (1.0, 100.0)
    ti_kev: tuple[float, float] = (1.0, 100.0)
    equal_temperatures: bool = False


# Powers are of order 1e-35 W m^3 and rates of order 1e-20 m^3/s.
_POWER = 1e-35
_RATE = 1e-20


def optimize(
    te_kev: float | None = None,
    gain: float = 1.0,
    beam: bool = True,
    limits: Limits = Limits(),
    **fixed,
) -> Plasma:
    """Find the plasma that needs the least n_e tau_E for a given gain.

    The search varies T_i, and for a beam also its energy, density and the
    thermal fuel mix. Auxiliary heating of either species may be any amount
    that is not negative. With te_kev None the electron temperature also varies.
    Further keywords are fixed properties of Plasma, such as its impurities.
    """
    found = [_search(te_kev, gain, beam, limits, start, fixed) for start in _starts(te_kev)]
    found = [plasma for plasma in found if plasma is not None]
    if not found:
        raise RuntimeError("no plasma satisfies the constraints")
    return max(found, key=lambda plasma: plasma.loss_rate(gain))


def _starts(te_kev: float | None) -> tuple[Plasma, ...]:
    """Guesses on both branches of the beam problem, plus a hot thermal plasma.

    Optima with ions cooler and hotter than electrons can differ by only a
    few percent, so every search must try both.
    """
    cool, warm, hot = (te_kev or guess for guess in (6.0, 10.0, 25.0))
    return (
        Plasma(cool, 0.85 * cool, 170.0, 0.1, 0.15),
        Plasma(warm, max(1.2 * warm, 20.0), 130.0, 0.16, 0.3),
        Plasma(hot, max(hot, 25.0), 150.0, 0.01, 0.5),
    )


def _search(te_kev, gain, beam, limits, guess, fixed, metal=None, floor=0.0) -> Plasma | None:
    """One constrained search. With metal = (element, ion model), maximize its
    density instead, subject to a transport rate of at least floor."""
    names = [] if te_kev else ["te"]
    names += [] if limits.equal_temperatures else ["ti"]
    names += ["energy", "fraction", "mix"] if beam else []
    if metal:
        names += ["metal"]
        # At the metal limit 1 / (n tau_E) equals floor, which fixes this time.
        fixed = fixed | {"n_tau_fast": limits.fast_ratio / floor if floor else np.inf}
    elif beam and np.isfinite(limits.fast_ratio):
        names += ["fast"]
    bounds = {
        "te": tuple(np.log(limits.te_kev)),
        "ti": tuple(np.log(limits.ti_kev)),
        "energy": tuple(np.log(limits.beam_kev)),
        "fraction": (1e-4, limits.beam_fraction),
        "mix": (0.0, 1.0),
        "fast": (np.log(1e17), np.log(1e24)),
    }
    first = {
        "te": np.log(guess.te_kev),
        "ti": np.log(guess.ti_kev),
        "energy": np.log(guess.beam_kev),
        "fraction": guess.beam_fraction or 0.2,
        "mix": guess.deuterium,
        "fast": np.log(min(guess.n_tau_fast, 3e19)),
    }
    if metal:
        # Start where a thermal plasma sits on the limit and stay near it.
        # Far below the limit the linearized constraint barely sees the metal.
        first["metal"] = _thermal_metal_limit(guess, gain, metal, floor)
        bounds["metal"] = (first["metal"] - 1.5, first["metal"] + 1.5)

    @lru_cache(maxsize=64)
    def build(key: tuple[float, ...]) -> Plasma | None:
        x = dict(zip(names, key, strict=True))
        te = float(np.exp(x["te"])) if "te" in x else te_kev
        ti = float(np.exp(x["ti"])) if "ti" in x else te
        energy = float(np.exp(x["energy"])) if beam else 150.0
        state = dict(te_kev=te, ti_kev=ti, beam_kev=energy)
        if beam:
            state |= dict(beam_fraction=float(x["fraction"]), deuterium=float(x["mix"]))
            if energy <= 1.05 * _HANDOFF * max(te, ti):
                return None
        if "fast" in x:
            state["n_tau_fast"] = float(np.exp(x["fast"]))
        if metal:
            state["impurities"] = (mixed_metal(metal[0], float(np.exp(x["metal"])), **metal[1]),)
        try:
            return Plasma(**(state | fixed))
        except ValueError:
            return None

    def objective(x) -> float:
        if metal:
            return -x[names.index("metal")]
        plasma = build(tuple(x))
        return 1e3 if plasma is None else -plasma.loss_rate(gain) / _RATE

    def constraints(x) -> NDArray:
        plasma = build(tuple(x))
        if plasma is None:
            return np.full((5 if beam else 2) + bool(metal), -1e3)
        rate = plasma.loss_rate(gain)
        out = [p / _POWER for p in plasma._auxiliary(rate)]
        if metal:
            out.append((rate - floor) / _RATE)
        if beam:
            supplied = plasma.n_d * rate - limits.particle_ratio * plasma.source
            fast = 0.0
            if "fast" in names:
                fast = np.log(limits.fast_ratio / max(rate, 1e-30) / plasma.n_tau_fast)
            pressure = 1.0
            if np.isfinite(limits.fast_pressure):
                pressure = limits.fast_pressure - plasma.fast_pressure_ratio
            out += [supplied / _RATE, fast, pressure]
        return np.array(out)

    box = [bounds[n] for n in names]
    x0 = np.array([np.clip(first[n], *bounds[n]) for n in names])
    if not names:
        return Plasma(te_kev, te_kev, **fixed)
    result = minimize(
        objective,
        x0,
        method="SLSQP",
        bounds=box,
        constraints={"type": "ineq", "fun": constraints},
        options={"maxiter": 200, "ftol": 1e-8},
    )
    plasma = build(tuple(result.x))
    if plasma is None or constraints(result.x).min() < -1e-5:
        return None
    if metal and abs(result.x[-1] - first["metal"]) > 1.499:
        return None  # Stopped at the edge of the window, not at a physical limit.
    return plasma


def beam_gain(te_kev: float, ti_kev: float, beam_kev: float | None = None, **state) -> float:
    """Beam-target fusion energy over beam energy at fixed temperatures.

    This treats the hot electrons as free. The thermal fuel is pure tritium
    and the beam is dilute. Without beam_kev the best energy is used.
    """

    def value(energy: float) -> float:
        plasma = Plasma(te_kev, ti_kev, energy, deuterium=0.0, **state)
        return plasma.n_t * plasma.beam.reactions * DT.release_kev / energy

    if beam_kev is not None:
        return value(beam_kev)
    low = np.log(max(40.0, 1.1 * _HANDOFF * max(te_kev, ti_kev)))
    best = minimize_scalar(
        lambda x: -value(float(np.exp(x))), bounds=(low, np.log(2000)), method="bounded"
    )
    return -float(best.fun)


# Host atoms per hydrogen atom in the crystals studied elsewhere in this package.
CRYSTALS = {"Ti": ("TiD2", 0.5), "Zr": ("ZrD2", 0.5), "Pd": ("PdD", 1.0)}


def mixed_metal(element: str, per_hydrogen: float, **ion) -> Impurity:
    """Impurity density for a number of metal atoms per hydrogen nucleus."""
    charge = Impurity(element, 0.0, **ion).charge
    return Impurity(element, per_hydrogen / (1 + charge * per_hydrogen), **ion)


def metal_limit(
    element: str,
    n_tau: float = np.inf,
    gain: float = 1.0,
    beam: bool = False,
    limits: Limits = Limits(),
    **ion,
) -> float:
    """Most metal atoms per hydrogen nucleus that still allow the gain."""

    floor = 1 / n_tau
    if optimize(None, gain, beam, limits).loss_rate(gain) <= floor:
        return 0.0
    # A beam-heated plasma may run with its beam off, so the thermal limit applies.
    counts = [metal_limit(element, n_tau, gain, limits=limits, **ion)] if beam else []
    for te, ti in ((12.0, 25.0), (20.0, 40.0), (30.0, 60.0)):
        start = Plasma(te, ti, 150.0, 0.03, 0.45)
        plasma = _search(None, gain, beam, limits, start, {}, (element, ion), floor)
        if plasma is not None:
            counts.append(plasma.impurities[0].fraction / (plasma.fuel + plasma.beam_fraction))
    if len(counts) == beam:
        raise RuntimeError(f"no converged search for {element} at n tau {n_tau:.3g}")
    return max(counts)


def _thermal_metal_limit(guess: Plasma, gain: float, metal, floor: float) -> float:
    """Logarithm of the metal density per hydrogen at fixed temperatures."""

    def excess(x: float) -> float:
        ion = mixed_metal(metal[0], float(np.exp(x)), **metal[1])
        plasma = Plasma(guess.te_kev, guess.ti_kev, impurities=(ion,))
        return (plasma.loss_rate(gain) - floor) / _RATE

    low, high = np.log(1e-5), np.log(10.0)
    return brentq(excess, low, high, xtol=1e-3) if excess(low) > 0 > excess(high) else np.log(1e-3)


def largest_thermal_gain(impurities: tuple[Impurity, ...], n_tau: float = np.inf) -> Plasma:
    """Thermal plasma with the highest gain, by a grid over both temperatures."""
    grid = np.geomspace(5, 100, 22)
    best, value = None, -np.inf
    for te in grid:
        for ti in grid[grid >= te]:
            plasma = Plasma(te, ti, impurities=impurities)
            if min(plasma._auxiliary(1 / n_tau)) < 0:
                continue
            if (gain := plasma.gain(n_tau)) > value:
                best, value = plasma, gain
    if best is None:
        raise RuntimeError("no steady state on the grid")
    return best


def electricity(
    gain: float,
    conversion: float = 0.40,
    heating: float = 0.40,
    blanket: float = 1.0,
) -> dict[str, float]:
    """Electricity per unit of heating power absorbed by the plasma.

    conversion turns all heat leaving the plasma into electricity. heating is
    wall-plug power to absorbed power. blanket multiplies neutron energy.
    Magnets, cooling, pumping and tritium handling are left out.
    """
    if not gain >= 0 or not 0 < conversion < 1 or not 0 < heating <= 1 or not blanket > 0:
        raise ValueError("gain and efficiencies are out of range")
    charged = DT.charged_kev / DT.release_kev
    heat = charged + (1 - charged) * blanket
    out = conversion * (1 + gain * heat)
    return {
        "electricity_in": 1 / heating,
        "electricity_out": out,
        "ratio": out * heating,
        "gain_to_break_even": (1 / (heating * conversion) - 1) / heat,
    }


SAME = Limits(fast_ratio=1.0)
MODES = {
    "thermal, equal temperatures": (False, Limits(equal_temperatures=True)),
    "thermal, free temperatures": (False, Limits()),
    "beam, one confinement time": (True, SAME),
    "beam, no fast-ion loss": (True, Limits()),
}


def _row(plasma: Plasma, gain: float = 1.0) -> dict[str, float]:
    """Operating point at the least confinement for a gain."""
    n_tau = plasma.n_tau_for_gain(gain)
    if not np.isfinite(n_tau):
        return {"te_kev": plasma.te_kev, "ti_kev": plasma.ti_kev, "n_tau_s_m3": np.inf}
    heating = plasma.fusion / gain
    aux = plasma.auxiliary(n_tau)
    row = {
        "te_kev": plasma.te_kev,
        "ti_kev": plasma.ti_kev,
        "n_tau_s_m3": n_tau,
        # Reduces to n T tau for equal temperatures and pure hydrogen fuel.
        "n_t_tau_kev_s_m3": plasma.thermal_kev / 3 * n_tau,
        "beam_kev": np.nan,
        "beam_ion_fraction": plasma.beam_fraction,
        "thermal_d_fraction": plasma.n_d,
        "thermal_t_fraction": plasma.n_t,
        "beam_share_of_heating": plasma.beam_power / heating,
        "aux_electron_share": aux[0] / heating,
        "aux_ion_share": aux[1] / heating,
        "beam_share_of_fusion": plasma.beam_fusion / plasma.fusion,
        "radiated_over_heating": plasma.radiated / heating,
        "fast_over_thermal_energy": plasma.fast_pressure_ratio,
        "slowing_over_confinement": 0.0,
        "fast_ion_energy_lost": 0.0,
    }
    if plasma.beam_fraction:
        row["beam_kev"] = plasma.beam_kev
        row["slowing_over_confinement"] = replace(plasma, n_tau_fast=np.inf).beam.n_time / n_tau
        row["fast_ion_energy_lost"] = plasma.beam.escaped
    return row


def _confinement() -> list[dict]:
    rows = []
    for te in (3, 3.5, 4, 4.25, 4.5, 5, 5.5, 6, 7, 8, 9, 10, 12, 15, 20, 25, 30, 40, None):
        for mode, (beam, limits) in MODES.items():
            plasma = optimize(te, beam=beam, limits=limits)
            kind = "scan" if te else "minimum"
            rows.append({"mode": mode, "kind": kind} | _row(plasma))
    return rows


def _coulomb() -> list[dict]:
    rows = []
    for log in (10.0, 13.0, 15.0, 17.0, 20.0):
        row = {"coulomb_log": log}

        def excess(te: float) -> float:
            return beam_gain(te, te, coulomb_log=log) - 1

        row["free_electron_gain_1_te_kev"] = brentq(excess, 1.0, 10.0, xtol=1e-3)
        row["free_electron_gain_at_10_kev"] = beam_gain(10.0, 10.0, coulomb_log=log)
        for mode in list(MODES)[1:]:
            beam, limits = MODES[mode]
            best = _row(optimize(None, beam=beam, limits=limits, coulomb_log=log))
            for key in ("n_tau_s_m3", "te_kev", "ti_kev"):
                row[f"{mode}: {key}"] = best[key]
        rows.append(row)
    return rows


SENSITIVITY = {
    "baseline": (SAME, {}),
    "fast ions confined 3 tau_E": (Limits(fast_ratio=3.0), {}),
    "fast ions confined 10 tau_E": (Limits(fast_ratio=10.0), {}),
    "no fast-ion loss, fast energy at most half of thermal": (Limits(fast_pressure=0.5), {}),
    "beam deuterium removed at once": (Limits(fast_ratio=1.0, particle_ratio=0.0), {}),
    "beam deuterium kept 3 tau_E": (Limits(fast_ratio=1.0, particle_ratio=3.0), {}),
    "equal temperatures": (Limits(fast_ratio=1.0, equal_temperatures=True), {}),
    "ion Coulomb log 22": (SAME, {"coulomb_log_ion": 22.0}),
    "no alpha heating": (SAME, {"alpha_confined": 0.0}),
    "twice the radiation": (SAME, {"radiation": 2.0}),
    "2% helium": (SAME, {"impurities": (Impurity("He", 0.02),)}),
}


def _sensitivity() -> list[dict]:
    rows = []
    for name, (limits, state) in SENSITIVITY.items():
        # Beam limits other than equal temperatures do not affect a thermal plasma.
        same = limits != SAME and not limits.equal_temperatures
        for beam in (True,) if same else (True, False):
            best = _row(optimize(None, beam=beam, limits=limits, **state))
            rows.append({"case": name, "beam": beam} | best)
    return rows


# Radiation and charge assumptions, from least to most complete.
ION_MODELS = {
    "bremsstrahlung only, fully stripped": {},
    "bremsstrahlung only, ten bound electrons": {"bound": 10},
    "with line radiation, fully stripped": {"lines": True},
    "with line radiation, ten bound electrons": {"bound": 10, "lines": True},
}


def _metals() -> list[dict]:
    rows = []
    for element, (crystal, ratio) in CRYSTALS.items():
        for name, ion in ION_MODELS.items():
            mixed = mixed_metal(element, ratio, **ion)
            best = largest_thermal_gain((mixed,))
            row = {"element": element, "ion_model": name}
            limit = metal_limit(element, **ion)
            row["limit_per_hydrogen_any_confinement"] = limit
            row["limit_per_electron_any_confinement"] = mixed_metal(element, limit, **ion).fraction
            # Fast ions never escape and thermalized beam deuterium leaves at once.
            ideal = metal_limit(element, beam=True, limits=Limits(particle_ratio=0.0), **ion)
            row["limit_per_hydrogen_with_ideal_beam"] = ideal
            row |= {
                "crystal": crystal,
                "crystal_per_hydrogen": ratio,
                "crystal_over_limit": ratio / limit,
                "crystal_best_gain_any_confinement": best.gain(np.inf),
                "at_te_kev": best.te_kev,
                "at_ti_kev": best.ti_kev,
                "crystal_beam_gain_free_electrons_10_kev": beam_gain(
                    10.0, 10.0, impurities=(mixed,)
                ),
            }
            rows.append(row)
    return rows


def _metal_confinement() -> list[dict]:
    rows = []
    for element in CRYSTALS:
        for beam in (True, False):
            for n_tau in (3e19, 1e20):
                limit = metal_limit(element, n_tau, beam=beam, limits=SAME, lines=True)
                rows.append(
                    {
                        "element": element,
                        "beam": beam,
                        "n_tau_s_m3": n_tau,
                        "limit_per_hydrogen": limit,
                    }
                )
    return rows


# Central values and fusion over heating power from Tables 1 and 4 of Wurzel &
# Hsu, arXiv:2505.03834v6. T_e, T_i in keV, n_e in m^-3, tau_E in s, gain.
SHOTS = {
    "TFTR 76778": (11.5, 44.0, 8.5e19, 0.19, 0.28),
    "TFTR 80539": (13.0, 36.0, 1.02e20, 0.17, 0.27),
    "JET 42976": (14.0, 28.0, 4.1e19, 0.51, 0.63),
}


def _shots() -> list[dict]:
    rows = []
    for name, (te, ti, density, time, gain) in SHOTS.items():
        same = optimize(te, gain, limits=SAME).n_tau_for_gain(gain)
        row = {"shot": name, "te_kev": te, "ti_kev": ti, "gain": gain}
        row["central_n_tau_s_m3"] = density * time
        row["model_least_n_tau_same_gain"] = same
        row["measured_over_model"] = density * time / same
        row["model_least_n_tau_gain_1"] = optimize(te, limits=SAME).n_tau_for_gain()
        rows.append(row)
    return rows


STUDIES = {
    "confinement": _confinement,
    "coulomb": _coulomb,
    "sensitivity": _sensitivity,
    "metals": _metals,
    "metal_confinement": _metal_confinement,
    "tokamaks": _shots,
}


def _run(name: str) -> tuple[str, list[dict]]:
    return name, STUDIES[name]()


def _write_csv(path: Path, rows: list[dict]) -> None:
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            # Searches converge to about four digits. Print no more than that.
            writer.writerow({k: f"{v:.4g}" if isinstance(v, float) else v for k, v in row.items()})


def _summary(data: dict[str, list[dict]]) -> dict:
    ideal = brentq(lambda t: Plasma(t, t).alpha_power - Plasma(t, t).radiated, 2, 10)
    out: dict = {"ideal_ignition_kev": ideal}
    for name, gain in (("gain_1", 1.0), ("ignition", 1e12)):
        best = minimize_scalar(
            lambda t: Plasma(t, t).n_tau_for_gain(gain) * t, bounds=(6, 40), method="bounded"
        )
        out[f"thermal_{name}_n_t_tau_kev_s_m3"] = float(best.fun)
        out[f"thermal_{name}_at_kev"] = float(best.x)
    out["least_n_tau_for_gain_1"] = {
        row["mode"]: {k: row[k] for k in ("n_tau_s_m3", "te_kev", "ti_kev", "beam_kev")}
        for row in data["confinement"]
        if row["kind"] == "minimum"
    }
    out["electricity_at_gain_1"] = electricity(1.0)
    need = electricity(1.0)["gain_to_break_even"]
    out["least_n_tau_for_electric_break_even"] = {
        mode: optimize(None, need, beam, limits).n_tau_for_gain(need)
        for mode, (beam, limits) in MODES.items()
    }

    def rounded(value):
        if isinstance(value, dict):
            return {k: rounded(v) for k, v in value.items()}
        return float(f"{value:.4g}") if np.isfinite(value) else None

    return rounded(out)


def _figure(data: dict[str, list[dict]], path: Path) -> None:
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    from ..path_figure import BLUE, GRID, INK, MUTED, ORANGE

    style = {"font.size": 11, "axes.edgecolor": GRID, "text.color": INK}
    style |= {"axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED}
    with mpl.rc_context(style):
        fig = Figure(figsize=(13.2, 6.6), facecolor="white")
        fig.text(
            0.048, 0.925, "Gain 1 needs confinement and almost no metal", weight="bold", size=20
        )
        fig.text(
            0.048,
            0.868,
            "Steady D–T plasma. Gain is fusion power divided by external heating power. "
            "Radiation, transport and electron heating are paid for.",
            color=MUTED,
            size=11.4,
        )
        left = fig.add_axes([0.075, 0.125, 0.40, 0.60])
        right = fig.add_axes([0.63, 0.125, 0.335, 0.60])
        for ax in (left, right):
            ax.spines[["top", "right"]].set_visible(False)
            ax.tick_params(length=0, pad=6)
            ax.set_axisbelow(True)

        looks = {
            "thermal, equal temperatures": (BLUE, "--", "Thermal, ions as hot as electrons"),
            "thermal, free temperatures": (BLUE, "-", "Thermal, ions free to be hotter"),
            "beam, one confinement time": (
                ORANGE,
                "-",
                "Beam, one confinement time for all energy",
            ),
            "beam, no fast-ion loss": (ORANGE, "--", "Beam, fast ions never lost"),
        }
        for mode, (color, dash, label) in looks.items():
            rows = [r for r in data["confinement"] if r["mode"] == mode]
            scan = [r for r in rows if r["kind"] == "scan" and np.isfinite(r["n_tau_s_m3"])]
            x, y = np.array([(r["te_kev"], r["n_tau_s_m3"]) for r in scan]).T
            left.plot(x, y, color=color, ls=dash, lw=2, label=label)
            best = next(r for r in rows if r["kind"] == "minimum")
            left.plot(
                best["te_kev"], best["n_tau_s_m3"], "o", ms=8, color=color, mec="white", mew=1.5
            )
        left.set(xscale="log", yscale="log", xlim=(3, 41), ylim=(2e18, 3e21))
        left.set_xticks([3, 4, 5, 7, 10, 15, 20, 30, 40], [3, 4, 5, 7, 10, 15, 20, 30, 40])
        left.minorticks_off()
        left.grid(axis="y", color=GRID, lw=0.85)
        left.set_xlabel("Electron temperature (keV)", labelpad=8)
        left.set_ylabel("Electron density × confinement time (s/m³)", labelpad=8)
        left.set_title("Least confinement for gain 1", loc="left", pad=14, weight="bold", size=13.4)
        left.legend(
            facecolor="white",
            edgecolor="white",
            framealpha=1,
            loc="upper right",
            fontsize=10.2,
            handlelength=2.6,
        )

        names = {"Ti": "Titanium", "Zr": "Zirconium", "Pd": "Palladium"}
        for i, element in enumerate(CRYSTALS):
            rows = {r["ion_model"]: r for r in data["metals"] if r["element"] == element}
            key = "limit_per_hydrogen_any_confinement"
            bare, full = (
                rows[f"{kind}, fully stripped"][key]
                for kind in ("bremsstrahlung only", "with line radiation")
            )
            crystal = rows["with line radiation, fully stripped"]
            amount = crystal["crystal_per_hydrogen"]
            right.plot([full, amount], [i, i], color=GRID, lw=2, zorder=1)
            right.plot(full, i, "o", ms=10, color=BLUE, mec="white", mew=1.5)
            right.plot(bare, i, "o", ms=9, mfc="white", mec=BLUE, mew=1.8)
            right.plot(amount, i, "D", ms=9, color=INK, mec="white", mew=1.5)
            formula = crystal["crystal"].replace("2", "₂")
            right.text(
                np.sqrt(full * amount),
                i - 0.17,
                f"{formula} holds {crystal['crystal_over_limit']:.2g}× the limit",
                ha="center",
                size=10.6,
            )
            right.text(
                full, i + 0.21, f"{full:.2g}", ha="center", va="center", size=10, color=MUTED
            )
        right.set(xscale="log", xlim=(0.012, 1.6), ylim=(2.95, -0.55))
        right.set_yticks(range(3), [names[e] for e in CRYSTALS], color=INK, size=11.4)
        right.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1], ["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
        right.minorticks_off()
        right.grid(axis="x", color=GRID, lw=0.85)
        right.set_xlabel("Metal atoms per hydrogen nucleus", labelpad=8)
        right.set_title(
            "Metal limit with unlimited confinement",
            loc="left",
            pad=14,
            weight="bold",
            size=13.4,
        )
        right.legend(
            handles=[
                Line2D([], [], marker="o", ls="", ms=9, color=BLUE, label="With line radiation"),
                Line2D(
                    [],
                    [],
                    marker="o",
                    ls="",
                    ms=8,
                    mfc="white",
                    mec=BLUE,
                    mew=1.8,
                    label="Bremsstrahlung only",
                ),
                Line2D([], [], marker="D", ls="", ms=8, color=INK, label="Full crystal"),
            ],
            facecolor="white",
            edgecolor="white",
            framealpha=1,
            loc="lower center",
            ncols=3,
            fontsize=10.2,
            handletextpad=0.3,
            columnspacing=1.4,
        )
        fig.savefig(path, dpi=150)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, required=True, help="directory for tables and figure")
    parser.add_argument("--workers", type=int, default=2, help="parallel processes")
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    data = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for job in as_completed([pool.submit(_run, name) for name in STUDIES]):
            name, data[name] = job.result()
            _write_csv(args.out / f"{name}.csv", data[name])
            print(f"wrote {name}.csv", flush=True)
    (args.out / "summary.json").write_text(json.dumps(_summary(data), indent=2) + "\n")
    _figure(data, args.out / "hot_dt.png")
    print("wrote summary.json and hot_dt.png", flush=True)


if __name__ == "__main__":
    main()
