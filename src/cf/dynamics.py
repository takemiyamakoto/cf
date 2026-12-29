"""Reduced open quantum dynamics and energy accounting for one D–D stretch.

Two finite pulses drive nearest vibrational transitions. All phases of the
contact amplitudes in this basis are fixed by the origin convention in pair.py.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.constants import eV, hbar, k
from scipy.linalg import expm
from scipy.special import logsumexp

from .pair import Spectrum

HBAR = hbar / eV * 1e15  # eV fs
FUSION_EV = 3.65e6  # equal D-D branches, summed product kinetic energy
LN10 = math.log(10)


@dataclass(frozen=True)
class Drive:
    temperature_k: float = 300.0
    coupling: float = 0.04  # peak |F x01| / (E1-E0)
    detuning: float = 0.0  # fractional angular frequency shift
    phase_deg: float = 0.0  # second pulse relative to a continuous carrier
    cycles: int = 3  # per pulse
    gap: int = 1  # undriven cycles
    ringdown: int = 3
    steps_per_cycle: int = 48
    relaxation_fs: float = 1000.0
    dephasing_fs: float = 500.0

    def __post_init__(self):
        for name in ("cycles", "gap", "ringdown", "steps_per_cycle"):
            n = getattr(self, name)
            if type(n) is not int or not 0 <= n <= 4096:
                raise ValueError(f"invalid {name}")
        if self.steps_per_cycle < 12 or self.cycles < 1:
            raise ValueError("need positive cycles and at least 12 steps per cycle")
        if not (
            0 <= self.temperature_k <= 3000
            and 0 <= self.coupling <= 0.25
            and -0.5 <= self.detuning <= 1.0
            and math.isfinite(self.phase_deg)
        ):
            raise ValueError("invalid temperature, coupling, detuning or phase")
        for t in self.relaxation_fs, self.dephasing_fs:
            if not t > 0:
                raise ValueError("lifetimes must be positive")


def gibbs(e, temp):
    if temp == 0:
        return np.eye(1, len(e))[0]
    p = np.exp(-(e - e[0]) / (k / eV * temp))
    return p / p.sum()


def _bath(e, config, dt):
    """Exact finite-time map for separate adjacent jump channels + number dephasing."""
    n = len(e)
    gaps = np.diff(e)
    b = np.zeros(n - 1)
    if config.temperature_k:
        with np.errstate(over="ignore"):
            b = 1 / np.expm1(gaps / (k / eV * config.temperature_k))
    strength = np.arange(1, n) / config.relaxation_fs
    rates = np.diag(strength * (1 + b), 1) + np.diag(strength * b, -1)  # column = source
    out = rates.sum(axis=0)
    populations = expm((rates - np.diag(out)) * dt)
    diff = np.subtract.outer(np.arange(n), np.arange(n))
    decay = (out[:, None] + out[None, :]) / 2 + diff**2 / config.dephasing_fs
    return populations, np.exp(-dt * decay)


def _rate_trace(spectrum, rho):
    """Instantaneous rank-one contact, dephased control, high-level diagnostic."""
    scale = max(spectrum.log10_rates)
    a = 10 ** ((spectrum.log10_rates - scale) / 2)
    diag = a * a * rho.diagonal().real
    incoherent = float(diag.sum())
    coherent = float(a @ (rho.real @ a))
    if min(coherent, incoherent) <= 0:
        raise ArithmeticError("contact lost to roundoff; change basis or step size")
    return (
        math.log10(coherent) + scale,
        math.log10(incoherent) + scale,
        float(diag[-max(2, len(diag) // 8) :].sum() / incoherent),
    )


def _kick(generator, z):
    # Real tridiagonal position matrix. A dense eigenbasis transformation of a
    # near-identity kick would inject ~eps noise into distant, rare levels.
    # The exponential from a short banded recurrence retains their hierarchy.
    w = abs(z) * 2 * max(abs(generator))
    if w > 0.5:
        raise ValueError("drive under-resolved. Increase steps_per_cycle")
    n = len(generator) + 1
    term = np.eye(n, dtype=complex)
    u = term.copy()
    if w:
        for j in range(1, 17):
            d = (1j * z / j) * generator[:, None]
            nxt = np.zeros_like(term)
            nxt[:-1] = d * term[1:]
            nxt[1:] += d * term[:-1]
            u += nxt
            term = nxt
    return u


@dataclass
class Trace:
    times_fs: np.ndarray
    log10_rates: np.ndarray
    log10_diagonal_rates: np.ndarray
    mean_a: np.ndarray
    excess_ev: np.ndarray
    force_ev_a: np.ndarray
    work_ev: np.ndarray
    to_bath_ev: np.ndarray
    edge_fraction: np.ndarray
    purity: np.ndarray
    rho: np.ndarray
    positive_work_ev: float
    log10_subspace_rate_bound: float

    def summary(self, efficiency=1.0, overhead_ev=0.0):
        """One driven window. Cost per active pair. Credit no recovered negative kicks."""
        if not (0 < efficiency <= 1 and math.isfinite(overhead_ev) and overhead_ev >= 0):
            raise ValueError("invalid efficiency or overhead")
        weights = np.ones(len(self.times_fs))
        weights[[0, -1]] = 0.5

        def integrate(rate):
            return float(
                (logsumexp(rate * LN10, b=weights) + math.log(self.times_fs[1] * 1e-15)) / LN10
            )

        events = integrate(self.log10_rates)
        diag = integrate(self.log10_diagonal_rates)
        input_ev = self.positive_work_ev / efficiency + overhead_ev
        duration_s = self.times_fs[-1] * 1e-15
        # Trace(R rho) <= lambda_max(R) = sum R_nn for rank-one R; this
        # applies only to the subspace spanned by the computed eigenstates.
        upper = self.log10_subspace_rate_bound + math.log10(duration_s)
        offset = math.log10(FUSION_EV) - math.log10(input_ev) if input_ev > 0 else None
        return {
            "duration_fs": float(self.times_fs[-1]),
            "log10_events": events,
            "log10_diagonal_events": diag,
            "interference_factor": 10.0 ** (events - diag),
            "log10_gain": events + offset if offset is not None else None,
            "log10_subspace_gain_bound": upper + offset if offset is not None else None,
            "input_ev": input_ev,
            "positive_work_ev": self.positive_work_ev,
            "net_work_ev": float(self.work_ev[-1]),
            "heat_ev": float(self.to_bath_ev[-1]),
            "residual_ev": float(self.excess_ev[-1]),
            "balance_error_ev": float(np.max(abs(self.excess_ev + self.to_bath_ev - self.work_ev))),
            "max_edge_contact_fraction": float(max(self.edge_fraction)),
            "peak_excursion_a": float(max(abs(self.mean_a - self.mean_a[0]))),
            "final_trace_error": float(abs(np.trace(self.rho) - 1)),
            "min_final_eigenvalue": float(np.linalg.eigvalsh(self.rho)[0]),
        }


def propagate(spectrum: Spectrum, drive: Drive, *, integrated_density=None) -> Trace:
    """Split free + dissipative half steps around each midpoint force impulse."""
    e = spectrum.energies_ev
    n = len(e)
    if n < 4 or not np.all(np.diff(e) > 0):
        raise ValueError("need four or more ordered levels")
    gap = e[1] - e[0]
    omega = (1 + drive.detuning) * gap / HBAR
    ns = drive.steps_per_cycle
    dt = 2 * math.pi / (omega * ns)
    nt = (2 * drive.cycles + drive.gap + drive.ringdown) * ns
    times = dt * np.arange(nt + 1)
    phase = np.deg2rad(drive.phase_deg)
    t = np.arange(nt) + 0.5
    z = t / ns
    start = drive.cycles + drive.gap

    def pulse(x):
        return np.sin(np.pi * np.clip(x / drive.cycles, 0, 1)) ** 2 * ((x > 0) & (x < drive.cycles))

    field = pulse(z) * np.cos(2 * np.pi * z) + pulse(z - start) * np.cos(2 * np.pi * z + phase)
    x = (spectrum.psi * spectrum.x_a) @ spectrum.psi.T * spectrum.dx_a
    adjacent = np.diag(x, 1)
    if abs(adjacent[0]) < 1e-10:
        raise ArithmeticError("the fundamental transition is dark")
    forces = field * drive.coupling * gap / abs(adjacent[0])
    p = gibbs(e, drive.temperature_k)
    rho = np.diag(p).astype(complex)
    pop, decay = _bath(e, drive, dt / 2)
    rot = np.exp(-0.5j * dt * (e - e[0]) / HBAR)
    free = decay * rot[:, None] * rot.conj()[None, :]
    idx = np.diag_indices(n)

    def half_step():
        occ = rho.diagonal().real.copy()
        rho[:] *= free
        rho[idx] = pop @ occ
        return float((occ - rho.diagonal().real) @ e)

    rates, diags, mean, excess, heat, work, edge, purity = np.zeros((8, nt + 1))

    if integrated_density is not None:
        if integrated_density.shape != (n, n) or not np.iscomplexobj(integrated_density):
            raise ValueError("integrated density requires a square complex buffer for all levels")
        integrated_density.fill(0)

    def record(i):
        if integrated_density is not None:
            # Trapezoidal integral in seconds for additional channel observables.
            integrated_density[:] += (dt * 1e-15 * (0.5 if i in (0, nt) else 1.0)) * rho
        rates[i], diags[i], edge[i] = _rate_trace(spectrum, rho)
        mean[i] = np.sum(x * rho.real)
        excess[i] = (rho.diagonal().real - p) @ e
        purity[i] = np.vdot(rho, rho).real

    record(0)
    spent = 0.0
    # Identical pulse magnitudes and opposite signs recur within a cycle.
    kicks = {}
    for i, f in enumerate(forces, 1):
        q = half_step()
        dw = 0.0
        if f:
            key = float(f)
            if key not in kicks:
                if len(kicks) > 1024:
                    kicks.clear()
                kicks[key] = _kick(adjacent, f * dt / HBAR)
            unitary = kicks[key]
            old = rho.diagonal().real.copy()
            rho = unitary @ rho @ unitary.conj().T
            rho = (rho + rho.conj().T) * 0.5
            dw = float((rho.diagonal().real - old) @ e)
            spent += max(dw, 0.0)
        work[i] = work[i - 1] + dw
        heat[i] = heat[i - 1] + q + half_step()
        record(i)
    return Trace(
        times,
        rates,
        diags,
        mean,
        excess,
        np.r_[0.0, forces],
        work,
        heat,
        edge,
        purity,
        rho,
        spent,
        float(logsumexp(spectrum.log10_rates * LN10) / LN10),
    )
