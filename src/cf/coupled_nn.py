"""Nonperturbative deuteron fit and zero-energy triplet scattering.

See docs/coupled_nn.md for the interaction, data, boundary conditions and
the distinction between the coupled deuteron and its scalar projection.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.integrate import simpson, solve_bvp

from . import pionless as nn

KINETIC = 2 * nn.KIN  # ℏ²/m_N, MeV fm²
CENTRAL_CUTOFF = np.sqrt(2 * nn.INTERACTION[6])
BINDING = 2.224575  # MeV, Schiavilla et al., arXiv:2102.02327, Table V
SCATTERING_LENGTH = 5.419  # fm, ibid., Table VI
KAPPA = np.sqrt(BINDING / KINETIC)


@dataclass(frozen=True)
class CoupledCalibration:
    """Gaussian interaction and deuteron properties in MeV and fm."""

    cutoff: float
    eta: float
    strength: float  # MeV/fm²
    central: float  # MeV
    central_cutoff: float
    binding_mev: float
    asymptotic_s: float  # fm^(-1/2)
    d_probability: float
    scattering_length_fm: float
    effective_range_fm: float
    fit_scattering: bool


def _equations(r, y, params, cutoff):
    central, strength = params[:2]
    scale = params[2] if len(params) == 3 else CENTRAL_CUTOFF
    v = central * np.exp(-((scale * r / 2) ** 2)) / KINETIC
    t = strength * np.exp(-((cutoff * r / 2) ** 2)) / KINETIC

    def pair(f, df, g, dg, energy):
        # u = r f, w = r³ g. solve_bvp adds −2 f'/r and −6 g'/r.
        return [
            df,
            (v - energy) * f + np.sqrt(8) * t * r**4 * g,
            dg,
            (v - energy - 2 * t * r**2) * g + np.sqrt(8) * t * f,
        ]

    return np.array(pair(*y[:4], -(KAPPA**2)) + pair(*y[4:], 0.0))


def _boundary(left, right, params, radius, eta):
    f, df, g, dg, f0, df0, g0, dg0 = right
    x = KAPPA * radius
    p = 1 + 3 / x + 3 / x**2
    conditions = [
        left[0] - 1,
        *left[1::2],  # all four derivatives vanish at the regular origin
        radius * df + (x + 1) * f,
        radius * dg + (x + 3 + (3 / x + 6 / x**2) / p) * g,
        radius**2 * g - eta * p * f,
        radius**2 * df0 + 1,  # u₀ − r u₀' = 1
        radius * dg0 + 5 * g0,  # w₀ proportional to 1/r²
    ]
    if len(params) == 3:
        conditions.append(radius * f0 + radius / SCATTERING_LENGTH - 1)
    return np.array(conditions)


@lru_cache(maxsize=32)
def _solution(cutoff, eta, fit_scattering):
    if not np.isfinite(cutoff) or cutoff <= 0 or not np.isfinite(eta):
        raise ValueError("expected a positive finite tensor cutoff and finite D/S ratio")
    radius = 14 / min(1.0, cutoff)
    grid = np.linspace(0, radius, 301)
    if fit_scattering:
        initial, wave, _ = _solution(cutoff, eta, False)
        seed = wave(grid)
        guess = [initial.central, initial.strength, initial.central_cutoff]
    else:
        seed = np.zeros((8, len(grid)))
        seed[0] = np.exp(-0.2 * grid**2)
        seed[1] = -0.4 * grid * seed[0]
        seed[4] = 1 / np.sqrt(1 + grid**2) - 1 / SCATTERING_LENGTH
        seed[5] = -grid / (1 + grid**2) ** 1.5
        guess = [nn.INTERACTION[3], -13 * (cutoff / CENTRAL_CUTOFF) ** 5 * eta / 0.0256]
    result = solve_bvp(
        lambda r, y, p: _equations(r, y, p, cutoff),
        lambda lft, rgt, p: _boundary(lft, rgt, p, radius, eta),
        grid,
        seed,
        p=guess,
        S=np.diag([0, -2, 0, -6] * 2),
        tol=1e-9,
        max_nodes=10000,
    )
    if not result.success or not np.isfinite(result.p).all():
        raise RuntimeError(f"coupled NN calibration failed: {result.message}")
    central, strength = result.p[:2]
    scale = result.p[2] if fit_scattering else CENTRAL_CUTOFF
    if scale * radius < 14:
        raise ArithmeticError("central force extends beyond the matching surface")
    r = np.linspace(0, radius, 4001)
    f, _, g, _, f0, _, g0, _ = result.sol(r)
    u, w = r * f, r**3 * g
    u0, w0 = r * f0, r**3 * g0
    # The ground state has both components of one sign after making V_SD negative.
    if np.any(f <= 0) or (eta != 0 and np.any(strength * g >= 0)):
        raise ArithmeticError("coupled NN solution is not on the nodeless ground-state branch")
    x = KAPPA * radius
    p = 1 + 3 / x + 3 / x**2
    s_tail = u[-1] ** 2 / (2 * KAPPA)
    d_tail = (w[-1] / p) ** 2 * (0.5 + 3 / x + 6 / x**2 + 3 / x**3) / KAPPA
    d_norm = simpson(w**2, x=r) + d_tail
    norm = simpson(u**2, x=r) + s_tail + d_norm
    length = radius / (1 - u0[-1])
    effective = 2 * (simpson((1 - r / length) ** 2 - u0**2 - w0**2, x=r) - radius * w0[-1] ** 2 / 3)
    fit = CoupledCalibration(
        cutoff=cutoff,
        eta=eta,
        strength=float(strength),
        central=float(central),
        central_cutoff=float(scale),
        binding_mev=BINDING,
        asymptotic_s=float(u[-1] * np.exp(x) / np.sqrt(norm)),
        d_probability=float(d_norm / norm),
        scattering_length_fm=float(length),
        effective_range_fm=float(effective),
        fit_scattering=fit_scattering,
    )
    return fit, result.sol, np.sqrt(norm)


def calibrate(cutoff=1.29624, eta=0.0256, *, fit_scattering=False) -> CoupledCalibration:
    """Fit central and tensor strengths, optionally also the central range."""
    return _solution(float(cutoff), float(eta), fit_scattering)[0]


def waves(fit, radius_fm):
    """Normalized reduced (u, w), in fm^(-1/2), at arbitrary physical separations."""
    r = np.asarray(radius_fm, dtype=float)
    if np.any(r < 0) or not np.isfinite(r).all():
        raise ValueError("expected finite nonnegative radii in fm")
    model, wave, normalization = _solution(fit.cutoff, fit.eta, fit.fit_scattering)
    if fit != model:
        raise ValueError("inconsistent coupled NN calibration")
    edge = wave.x[-1]
    inside = np.minimum(r, edge)
    f, _, g, *_ = wave(inside)
    x = KAPPA * np.maximum(r, edge)
    tail = fit.asymptotic_s * np.exp(-x)
    u = np.where(r <= edge, inside * f / normalization, tail)
    w = np.where(r <= edge, inside**3 * g / normalization, tail * fit.eta * (1 + 3 / x + 3 / x**2))
    return u, w


def s_cluster(fit, count=10) -> nn.Cluster:
    """Project u into the scalar Jacobi basis and renormalize its S part to one.

    Cluster.energy carries the full deuteron pole. It is not the central-only
    expectation of the projected state.
    """
    if count < 1:
        raise ValueError("expected at least one deuteron width")
    a = 1 / np.geomspace(0.36, 12.0, count) ** 2
    metric = (2 * np.sqrt(a[:, None] * a) / (a[:, None] + a)) ** 1.5
    r = np.linspace(0, 100, 10001)
    u, _ = waves(fit, r)
    # With x = r/√2 a normalized Jacobi Gaussian has exponent −a r²/4.
    radial = 2 * (a[:, None] / 2) ** 0.75 / np.pi**0.25 * r * np.exp(-a[:, None] * r**2 / 4)
    overlaps = simpson(radial * u, x=r, axis=1)
    ortho = nn.orthogonalizer(metric, 1e-11)
    projected = ortho.T @ overlaps
    coeff = ortho @ (projected / np.linalg.norm(projected))
    return nn.Cluster(a[:, None, None], np.zeros(count, dtype=int), coeff, -fit.binding_mev)
