"""Break-even tests for one deuteron pair and the distance at which each is met.

The pair model is cf.pair with the pulses of cf.dynamics. Distances are in Å,
quanta in meV and rates in s^-1. A screening length of math.inf means the bare
repulsion and 0 means no repulsion at all. See docs/required.md.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from functools import cache

import numpy as np
from scipy.constants import eV
from scipy.optimize import brentq, minimize_scalar

from .. import crystals, dynamics, pair
from ..dynamics import FUSION_EV, LN10, Drive
from ..molecule import potential_ev
from ..study import thermal_tail

LEVELS = 40
TEMPERATURE_K = 300.0
POWER_W_CM3 = 1.0
STANDARD = Drive(temperature_k=TEMPERATURE_K, coupling=0.04, phase_deg=0.0, steps_per_cycle=40)

# Limits enforced by pair.solve. Results outside them carry solver = "extended".
_PUBLIC = {"distance_a": (0.3, 10.0), "quantum_mev": (5.0, 500.0), "screening_a": (0.01, 10.0)}
# The input quantum should still be the vibration energy of the solved pair.
SCOPE_RATIO = 1.25
SHORTEST_A = 0.003  # end of the distance search, 300 fm


@dataclass(frozen=True)
class Well:
    distance_a: float
    quantum_mev: float
    screening_a: float

    def __post_init__(self):
        if not (0 < self.distance_a < math.inf and 0 < self.quantum_mev < math.inf):
            raise ValueError("distance and quantum must be positive and finite")
        if not self.screening_a >= 0:
            raise ValueError("screening length must be nonnegative")

    @property
    def public(self) -> bool:
        """Whether pair.solve accepts these inputs."""
        return all(low <= getattr(self, k) <= high for k, (low, high) in _PUBLIC.items())

    def mesh(self, levels: int = LEVELS) -> float:
        """Radial step in Å that resolves the wall, the distance and the top level."""
        fastest = math.sqrt(2 * levels * self.quantum_mev / 1000 / pair._KINETIC)
        wall = self.screening_a / 4 if self.screening_a else math.inf
        return min(0.003, self.distance_a / 20, wall, 0.3 / fastest)


def spectrum(well: Well, levels: int = LEVELS, dx_a: float | None = None) -> pair.Spectrum:
    """Solve the pair model, also outside the input limits of pair.solve.

    The equations and internal error checks are the same in both cases. The
    limits protect callers from inputs nobody had tested. cf.required.checks
    tests the ones used here.
    """
    dx = well.mesh(levels) if dx_a is None else dx_a
    d, q, length = well.distance_a, well.quantum_mev / 1000, well.screening_a
    if well.public and dx >= 1e-4:
        return pair.solve(d, well.quantum_mev, length, levels, dx_a=dx)
    if length:
        return pair._states(pair._trap(d, q, length), d, q, levels, dx)
    spring = q**2 / (4 * pair._KINETIC)
    return pair._states(lambda r: spring * (r - d) ** 2, d, q, levels, dx, charge=0.0)


def settled(well: Well, temperature_k: float = TEMPERATURE_K) -> pair.Spectrum:
    """Solve with more levels until the highest ones no longer matter.

    Stops when the top eighth carries less than one millionth of the undriven
    rate, or at 160 levels. Only soft wells at large distance need more than 40.
    """
    for levels in (LEVELS, 2 * LEVELS, 4 * LEVELS):
        s = spectrum(well, levels)
        if thermal_tail(s, temperature_k) < 1e-6:
            break
    return s


@dataclass(frozen=True)
class Shape:
    """Where the pair actually is in its lowest state, and its lowest vibration energy."""

    mean_a: float
    spread_a: float
    gap_mev: float


def shape(s: pair.Spectrum) -> Shape:
    p = s.psi[0] ** 2 * s.dx_a
    mean = float(p @ s.x_a)
    variance = float(p @ (s.x_a - mean) ** 2)
    return Shape(mean, math.sqrt(variance), 1000 * float(s.energies_ev[1] - s.energies_ev[0]))


# Undriven pairs


def pair_density_cm3(crystal: str = "PdD") -> float:
    """Pairs per cm³ with each deuteron counted in exactly one pair."""
    return crystals.catalog()[crystal].density_d_m3 / 2 * 1e-6


def log10_power(log10_rate_s: float, pairs_cm3: float) -> float:
    """Log10 of fusion power in W/cm³, counting every reaction product."""
    return log10_rate_s + math.log10(pairs_cm3 * FUSION_EV * eV)


# Driven pairs


def reversed_force(s: pair.Spectrum) -> pair.Spectrum:
    """The same pair with its response to the force reversed.

    Flipping the sign of every second state flips every matrix element between
    neighbouring levels. That is the only place the force enters. The contact
    amplitudes stay as they are, so a pulse F acts on this pair as -F.
    """
    signs = (-1.0) ** np.arange(len(s.psi))
    return replace(s, psi=s.psi * signs[:, None])


def jump_rates(energies_ev: np.ndarray, drive: Drive) -> tuple[np.ndarray, np.ndarray]:
    """Rates per fs down from and up to each level n >= 1, as in cf.dynamics."""
    n = np.arange(1, len(energies_ev))
    thermal = np.zeros(len(n))
    if drive.temperature_k:
        with np.errstate(over="ignore"):
            thermal = 1 / np.expm1(np.diff(energies_ev) / (pair._KB * drive.temperature_k))
    return n * (1 + thermal) / drive.relaxation_fs, n * thermal / drive.relaxation_fs


def afterglow(s: pair.Spectrum, drive: Drive, rho: np.ndarray) -> float:
    """Extra contact from the end of the window until the pair has relaxed.

    Returns the integral over time of a'(rho(t) - rho_thermal)a in fs, with
    contact amplitudes scaled so that the largest is 1. Levels exchange
    population only with their neighbours. The levels from n upward must lose
    exactly their excess, which fixes the integrated flow across each gap.
    Solving gap by gap keeps the relative accuracy of rarely occupied levels
    that dominate contact. A general linear solver would lose it.
    """
    e = s.energies_ev
    equilibrium = dynamics.gibbs(e, drive.temperature_k)
    down, up = jump_rates(e, drive)
    excess = np.cumsum((rho.diagonal().real - equilibrium)[::-1])[::-1]
    lingering = np.zeros(len(e))
    for n in range(1, len(e)):
        lingering[n] = (up[n - 1] * lingering[n - 1] + excess[n]) / down[n - 1]
    lingering -= lingering.sum() * equilibrium

    leaving = np.append(0.0, down) + np.append(up, 0.0)
    level = np.arange(len(e))
    decay = (leaving[:, None] + leaving) / 2 + np.subtract.outer(level, level) ** 2 / (
        drive.dephasing_fs
    )
    np.fill_diagonal(decay, 1.0)
    coherence = (rho / (decay + 1j * np.subtract.outer(e, e) / dynamics.HBAR)).real
    np.fill_diagonal(coherence, 0.0)
    a = 10 ** ((s.log10_rates - s.log10_rates.max()) / 2)
    return float(a**2 @ lingering + a @ coherence @ a)


@dataclass(frozen=True)
class Balance:
    """Energy return of one pulse. Gains are base-10 logarithms unless signed.

    total_gain counts every fusion in the window, including those that would
    happen with no drive. window_gain subtracts them but keeps one direction
    of the force and stops with the window. It is a plain signed ratio.
    drive_gain counts extra fusions until the pair has relaxed and averages
    both directions of the force. Only drive_gain decides break-even.
    extra_ratio is the number of extra fusions divided by the undriven number
    in the window.
    """

    total_gain: float
    window_gain: float
    drive_gain: float
    extra_ratio: float
    work_ev: float
    passive_rate: float
    duration_s: float
    diagnostics: dict

    @property
    def breaks_even(self) -> bool:
        return self.drive_gain >= 0


def balance(s: pair.Spectrum, drive: Drive = STANDARD) -> Balance:
    """Compare the extra fusion energy caused by the drive with its positive work."""
    if not drive.coupling > 0:
        raise ValueError("a gain needs a drive")
    if not (math.isfinite(drive.relaxation_fs) and math.isfinite(drive.dephasing_fs)):
        raise ValueError("a pair that never relaxes has no complete yield")
    rate = pair.thermal_log10_rate(s, drive.temperature_k)
    extra, work, runs = [], [], []
    for levels in (s, reversed_force(s)):
        trace = dynamics.propagate(levels, drive)
        r = trace.summary()
        seconds = r["duration_fs"] * 1e-15
        passive = rate + math.log10(seconds)
        inside = math.expm1((r["log10_events"] - passive) * LN10)
        after = afterglow(levels, drive, trace.rho) / r["duration_fs"]
        extra.append((inside, after * 10 ** (float(s.log10_rates.max()) - rate)))
        work.append(r["positive_work_ev"])
        runs.append(r)
    ratio, cost = sum(map(sum, extra)) / 2, sum(work) / 2
    scale = passive + math.log10(FUSION_EV)
    return Balance(
        total_gain=runs[0]["log10_gain"],
        window_gain=extra[0][0] * 10.0 ** (scale - math.log10(work[0])),
        drive_gain=scale + math.log10(ratio / cost) if ratio > 0 else -math.inf,
        extra_ratio=ratio,
        work_ev=cost,
        passive_rate=rate,
        duration_s=seconds,
        diagnostics={
            "log10_events": max(r["log10_events"] for r in runs),
            "balance_error_ev": max(r["balance_error_ev"] for r in runs),
            "trace_error": max(r["final_trace_error"] for r in runs),
            "min_eigenvalue": min(r["min_final_eigenvalue"] for r in runs),
            "top_level_share": max(r["max_edge_contact_fraction"] for r in runs),
        },
    )


# A well that stiffens as it shrinks


@cache
def bond() -> tuple[float, float]:
    """Equilibrium distance in Å and harmonic quantum in meV of the D2 curve in cf.molecule."""

    def v(r):
        return float(potential_ev(np.array([r]))[0])

    r = minimize_scalar(v, bounds=(0.6, 0.9), method="bounded", options={"xatol": 1e-9}).x
    h = 2e-3
    curvature = (-v(r + 2 * h) + 16 * v(r + h) - 30 * v(r) + 16 * v(r - h) - v(r - 2 * h)) / (
        12 * h * h
    )
    return float(r), 1000 * math.sqrt(2 * pair._KINETIC * curvature)


def bond_quantum(distance_a: float) -> float:
    """Quantum in meV if D2 shrank to this distance with every length in proportion.

    Energies then scale as 1/length and the spring as 1/length³, so the quantum
    of a pair with unchanged mass scales as length^-1.5.
    """
    r, q = bond()
    return q * (r / distance_a) ** 1.5


# The inverse problem


@dataclass(frozen=True)
class Family:
    """Wells that differ only in distance. A quantum of None follows bond_quantum."""

    quantum_mev: float | None
    screening_a: float

    def well(self, distance_a: float) -> Well:
        q = bond_quantum(distance_a) if self.quantum_mev is None else self.quantum_mev
        return Well(distance_a, q, self.screening_a)

    def start(self, temperature_k: float = TEMPERATURE_K) -> float:
        """Distance in Å where the spring alone suppresses contact by about 80 decades.

        No test here can be met beyond it, with or without repulsion. A shrinking
        bond starts at twice the length of the real one, since without repulsion
        D2 itself already passes.
        """
        if self.quantum_mev is None:
            return 2 * bond()[0]
        q = self.quantum_mev / 1000
        warm = 1 / math.tanh(q / (2 * pair._KB * temperature_k)) if temperature_k else 1.0
        return math.sqrt(2 * pair._KINETIC / q * warm * 80 * LN10)

    def distances(self, stop: float = SHORTEST_A) -> np.ndarray:
        start = self.start()
        return np.geomspace(start, stop, 1 + math.ceil(math.log(start / stop) / math.log(1.8)))


def outermost(
    test: Callable[[float], float], grid: np.ndarray, tolerance: float = 5e-4
) -> float | None:
    """Largest x on a descending grid where test first turns nonnegative, or None.

    Walks down before refining, since test need not be monotonic. A passing
    range narrower than one grid step can be missed. tolerance is relative.
    """
    if len(grid) < 2 or not np.all(np.diff(grid) < 0) or not grid[-1] > 0:
        raise ValueError("need a descending positive grid")
    f = cache(lambda log_x: test(math.exp(log_x)))
    logs = [float(x) for x in np.log(grid)]
    if f(logs[0]) >= 0:
        raise ValueError("already met at the starting point")
    for high, low in zip(logs[:-1], logs[1:]):
        if f(low) >= 0:
            return math.exp(brentq(f, low, high, xtol=tolerance))
    return None


def power_margin(s: pair.Spectrum, pairs_cm3: float, temperature_k: float = TEMPERATURE_K) -> float:
    """Decades above 1 W/cm³ with no drive."""
    rate = pair.thermal_log10_rate(s, temperature_k)
    return log10_power(rate, pairs_cm3) - math.log10(POWER_W_CM3)


def drive_margin(s: pair.Spectrum, drive: Drive = STANDARD) -> float:
    """Decades above drive break-even, floored so that a root finder can use it."""
    return max(balance(s, drive).drive_gain, -1e4)


def scope_margin(s: pair.Spectrum, quantum_mev: float) -> float:
    """Nonnegative once the solved vibration exceeds the input quantum by 25%.

    There the repulsive wall sets the vibration, and the input no longer
    describes the pair it was measured for.
    """
    return shape(s).gap_mev / quantum_mev - SCOPE_RATIO


def required_screening(
    margin: Callable[[pair.Spectrum], float], distance_a: float, quantum_mev: float
) -> float | None:
    """Longest screening length in Å that passes at this distance and quantum.

    None means that even a pair with no repulsion fails. Zero means that only
    lengths below 0.001 Å pass.
    """

    def f(length):
        return margin(settled(Well(distance_a, quantum_mev, length)))

    if f(0.0) < 0:
        return None
    return outermost(f, np.geomspace(10.0, 1e-3, 9)) or 0.0
