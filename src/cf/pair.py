"""Reduced vibrational states and point contact for a single D–D pair.

Distances in ångströms, energies in eV except for the input mode quantum
in meV. See docs/pair.md for the physical approximation and numerical checks.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy import constants as sc
from scipy.linalg import eigh_tridiagonal, solve_banded
from scipy.linalg.lapack import dpttrf
from scipy.special import logsumexp

_MU = sc.physical_constants["deuteron mass"][0] / 2
_KINETIC = sc.hbar**2 / (2 * _MU * sc.eV * sc.angstrom**2)  # eV Å²
_COULOMB = sc.alpha * sc.hbar * sc.c / (sc.eV * sc.angstrom)  # eV Å
_KB = sc.k / sc.eV
# Both dominant branches, S(0) = 0.11 MeV barn. Koonin & Nauenberg (1989).
_S0 = 0.11e6 * sc.eV * 1e-28  # J m²
CONTACT_A3_S = _S0 / (math.pi * sc.alpha * _MU * sc.c * sc.angstrom**3)
_LN10 = math.log(10)
_Potential = Callable[[np.ndarray], np.ndarray]


@dataclass(frozen=True)
class Spectrum:
    """Index n enumerates vibrational states. psi[n,i] is reduced radial u_n(r_i).

    Each state has positive slope at the origin and unit integral of u² dr.
    The contact density uses |u'(0)|²/(4π), not the first grid sample.
    """

    x_a: np.ndarray
    dx_a: float
    potential_ev: np.ndarray
    energies_ev: np.ndarray
    psi: np.ndarray
    log10_contact_a3: np.ndarray
    log10_rates: np.ndarray


def _trap(distance: float, quantum: float, screening: float) -> _Potential:
    # A pure Yukawa plus an already measured curvature would count the
    # near-minimum contribution of the core twice. Subtract its Taylor jet.
    y0 = _COULOMB * math.exp(-distance / screening) / distance
    a = 1 / distance + 1 / screening
    b = 0.5 * (a**2 + 1 / distance**2)
    spring = quantum**2 / (4 * _KINETIC)

    def potential(r: np.ndarray) -> np.ndarray:
        dr = r - distance
        v = spring * dr**2
        inner = dr < 0
        x = r[inner]
        delta = dr[inner]
        correction = _COULOMB * np.exp(-x / screening) / x - y0 * (1 - a * delta + b * delta**2)
        # The exact remainder is non-negative, up to roundoff at the minimum.
        v[inner] += np.maximum(correction, 0)
        return v

    return potential


def _numerov_refine(v: np.ndarray, dx: float, energies: np.ndarray, u: np.ndarray):
    """A Rayleigh inverse iteration of the fourth-order compact Hamiltonian.

    H = B^{-1} K + V where B = tridiag(1,10,1)/12 and K is the familiar
    three-point kinetic matrix. Multiply the shift equation by B on the
    left so even inverse iteration uses only tridiagonal solves.
    """
    c = _KINETIC / dx**2
    band = np.zeros((3, v.size))
    mass = np.full_like(band, 1 / 12)
    mass[1] = 10 / 12
    for j, old in enumerate(energies):
        # Slight downward bias keeps the preconditioner nonsingular.
        z = (v - (old - 1e-9)) / 12
        band[0, 1:] = z[1:] - c
        band[2, :-1] = z[:-1] - c
        band[1] = 10 * z + 2 * c
        rhs = u[j] * (10 / 12)
        rhs[1:] += u[j, :-1] / 12
        rhs[:-1] += u[j, 1:] / 12
        y = solve_banded((1, 1), band, rhs, check_finite=False)
        u[j] = y / np.linalg.norm(y)
    ku = 2 * u
    ku[:, 1:] -= u[:, :-1]
    ku[:, :-1] -= u[:, 1:]
    hu = solve_banded((1, 1), mass, c * ku.T, check_finite=False).T + v * u
    eigenvalues = np.einsum("ji,ji->j", u, hu)
    residual = np.linalg.norm(hu - eigenvalues[:, None] * u, axis=1)
    return eigenvalues, residual.max()


def _cubic(values: np.ndarray, sample: np.ndarray) -> np.ndarray:
    """Four-point local interpolation of a uniformly sampled smooth log tail."""
    j = np.clip(np.floor(sample).astype(int), 1, len(values) - 3)
    s = sample - j
    return (
        -values[j - 1] * s * (s - 1) * (s - 2)
        + 3 * values[j] * (s + 1) * (s - 1) * (s - 2)
        - 3 * values[j + 1] * (s + 1) * s * (s - 2)
        + values[j + 2] * (s + 1) * s * (s - 1)
    ) / 6


def _regular_log_solution(
    potential: _Potential,
    energy: float,
    x: np.ndarray,
    dx: float,
    charge: float = _COULOMB,
) -> np.ndarray:
    """Return ln u(r) for the regular solution u'(0)=1 through the inner barrier.

    t=ln r, v=u/sqrt(r) transforms the point-charge singularity into a
    smooth coefficient f=1/4+r²(V-E)/C in v''(t)=f v(t). Numerov's
    w=(1-h² f/12)v obeys w[i+1]=b[i] w[i]-w[i-1]. The pivots of a
    tridiagonal LDLᵀ factorization give w[i+1]/w[i] without forming w.
    """
    start = 1e-8  # numerical origin, inside the regular Coulomb extrapolation
    length = math.log(x[-1] / start)
    probe = np.geomspace(start, x[-1], 120)
    max_k = math.sqrt(0.25 + np.max(probe**2 * (potential(probe) - energy)) / _KINETIC)
    # Resolve both the log grid and the fastest local exponential.
    n = math.ceil(length * max(200, max_k / 0.05) * (0.002 / dx))
    h = length / n
    log_r = np.linspace(math.log(start), math.log(x[-1]), n + 1)
    r = np.exp(log_r)
    z = h**2 / 12 * (0.25 + r**2 * (potential(r) - energy) / _KINETIC)
    if np.max(z) >= 1 or np.min(z) < -1e-12:
        raise ArithmeticError("invalid Numerov mesh or match outside inner barrier")
    diagonal = (2 + 10 * z[:-1]) / (1 - z[:-1])
    # Frobenius expansion u(r)=r(1+charge*r/(2C)+charge²*r²/(12C²)+...).
    cr = r[:2] * charge / _KINETIC
    w0, w1 = np.sqrt(r[:2]) * (1 + cr / 2 + cr**2 / 12) * (1 - z[:2])
    diagonal[0] = w1 / w0
    ratios, _, info = dpttrf(diagonal, -np.ones(n - 1), overwrite_d=True, overwrite_e=True)
    if info:
        raise ArithmeticError("nonpositive pivot in forbidden-region propagation")
    log_w = np.empty(n + 1)
    log_w[0] = math.log(w0)
    log_w[1:] = log_w[0] + np.cumsum(np.log(ratios))
    log_u = log_w + 0.5 * log_r - np.log1p(-z)
    return _cubic(log_u, np.log(x / start) / h)


def _states(
    potential: _Potential,
    distance: float,
    quantum: float,
    levels: int,
    dx: float,
    charge: float = _COULOMB,
    *,
    gap_floor_ev: float | None = None,
) -> Spectrum:
    # The inner wall can at most compress the harmonic states into a half
    # oscillator. Extend past that turning point by eight oscillator lengths.
    scale = math.sqrt(2 * _KINETIC / quantum)
    end = distance + scale * (math.sqrt(4 * levels + 3) + 8)
    x = dx * np.arange(1, math.ceil(end / dx))
    v = potential(x)
    # Seed inverse iterations on a coarser mesh. Require the highest
    # eigenvalue's O(h²) shift to be small on the scale of a level spacing.
    seed_step = max(dx, min(0.016, 0.35 * scale / levels))
    seed_x = np.arange(1, math.ceil(end / seed_step)) * seed_step
    c = _KINETIC / seed_step**2
    energies, vectors = eigh_tridiagonal(
        potential(seed_x) + 2 * c,
        -c * np.ones(len(seed_x) - 1),
        select="i",
        select_range=(0, levels - 1),
        lapack_driver="stebz",
    )
    u = np.stack([np.interp(x, seed_x, col, left=0, right=0) for col in vectors.T])
    for _ in range(5):
        energies, residual = _numerov_refine(v, dx, energies, u)
        if residual < 2e-10:
            break
    # A symmetric double well can have a tunneling doublet much closer
    # than the oscillator spacing used to choose the computational grid.
    gap_floor = 0.1 * quantum if gap_floor_ev is None else gap_floor_ev
    if residual > 1e-8 or np.any(np.diff(energies) < gap_floor):
        raise ArithmeticError("unresolved eigenpair, reduce dx_a")
    contacts = np.empty(levels)
    for j, energy in enumerate(energies):
        # Eigenvectors in exponentially small regions contain absolute
        # roundoff. Replace the whole inner tail, including its phase.
        k = int(np.argmax(v < energy))
        if k < 2:
            if charge:
                raise ArithmeticError("unresolved inner turning point, reduce dx_a")
            # Smooth oscillator diagnostic without a forbidden region.
            derivative = (8 * u[j, 0] - u[j, 1]) / (6 * dx)
            u[j] *= np.sign(derivative)
            log_slope = math.log(abs(derivative))
        else:
            u[j] *= np.sign(u[j, k - 1])
            log_tail = _regular_log_solution(potential, energy, x[:k], dx, charge)
            log_slope = math.log(u[j, k - 1]) - log_tail[-1]
            # Keep the high-order eigenvector near its turning point.
            # Switch to the regular solution before roundoff dominates.
            split = int(np.searchsorted(log_tail, log_tail[-1] - 10))
            u[j, :split] = np.exp(log_slope + log_tail[:split])
        norm = math.sqrt(dx * (u[j] @ u[j]))
        u[j] /= norm
        contacts[j] = (2 * (log_slope - math.log(norm)) - math.log(4 * math.pi)) / _LN10
    return Spectrum(x, dx, v, energies, u, contacts, contacts + math.log10(CONTACT_A3_S))


def solve(
    distance_a: float,
    quantum_mev: float,
    screening_a: float,
    levels: int = 12,
    *,
    dx_a: float = 0.002,
) -> Spectrum:
    """Solve the conditional, independent-site radial pair model.

    screening_a is a Yukawa length, not a measured beam screening voltage.
    levels truncates the vibrational basis. Check thermal and driven rates
    against larger bases and smaller dx_a before interpreting them.
    """
    for name, value, lower, upper in (
        ("distance_a", distance_a, 0.3, 10.0),
        ("quantum_mev", quantum_mev, 5, 500),
        ("screening_a", screening_a, 0.01, 10.0),
        ("dx_a", dx_a, 0.0001, 0.01),
    ):
        if not math.isfinite(value) or not lower <= value <= upper:
            raise ValueError(f"{name} must be in [{lower}, {upper}]")
    if (
        isinstance(levels, bool)
        or not isinstance(levels, (int, np.integer))
        or not 1 <= levels <= 512
    ):
        raise ValueError("levels must be an integer in [1, 512]")
    quantum = quantum_mev / 1000
    if dx_a * math.sqrt(2 * levels * quantum / _KINETIC) > 0.4:
        raise ValueError("mesh too coarse for requested levels, reduce dx_a")
    return _states(_trap(distance_a, quantum, screening_a), distance_a, quantum, levels, dx_a)


def thermal_log10_rate(spectrum: Spectrum, temperature_k: float) -> float:
    """Log10 per-pair rate in s^-1 for a truncated Gibbs mixture."""
    if not math.isfinite(temperature_k) or temperature_k < 0:
        raise ValueError("temperature_k must be finite and nonnegative")
    if temperature_k == 0:
        return float(spectrum.log10_rates[0])
    ln_p = -(spectrum.energies_ev - spectrum.energies_ev[0]) / (_KB * temperature_k)
    return float((logsumexp(ln_p + spectrum.log10_rates * _LN10) - logsumexp(ln_p)) / _LN10)
