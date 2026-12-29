"""Reduced radial functions for the ⁵S₂ entrance and ℓ=2 rearrangement channels.

The Gaussian widths refer to physical cluster separations in fm. The matrices
exclude κ and the Coulomb charge product, as in cf.four_body. The ℓ=2 kinetic
form includes the centrifugal term in both the Gaussian and polynomial bases.
"""

import numpy as np
from scipy.special import eval_jacobi, kve, roots_legendre

from . import four_body as fb


def _check(widths, channel, ell):
    widths = np.asarray(widths, dtype=float)
    if (
        widths.ndim != 1
        or not widths.size
        or not np.isfinite(widths).all()
        or np.any(widths <= 0)
        or channel not in (0, 1, 2)
        or ell not in (0, 2)
    ):
        raise ValueError("expected positive Gaussian widths, channel 0–2 and ℓ=0 or 2")
    return widths


def direct(widths, channel, ell):
    """Infinite-space Gaussian norm, weak kinetic form and 1/r operator."""
    widths = _check(widths, channel, ell)
    if ell == 0:
        return fb._direct(widths)
    a, b = widths[:, None], widths[None, :]
    norm = (2 * np.sqrt(a * b) / (a + b)) ** 3.5
    kinetic = norm * (7 * a * b / (a + b))
    coulomb = norm * (16 / 15) * np.sqrt((a + b) / (2 * np.pi))
    return norm, kinetic, coulomb


def project(radius, widths, channel, ell, order, sigma, rcond):
    """Return norm, kinetic, 1/r, surface values, local projection and its rank."""
    widths = _check(widths, channel, ell)
    if not (radius > 0 and order > 2 and sigma > 0 and 0 < rcond < 1):
        raise ValueError("invalid radius, polynomial order, projection width or cutoff")
    if ell == 0:
        return fb._project(widths, radius, order, sigma, rcond)

    x, w = roots_legendre(max(192, 2 * order))
    t = (x[:, None] + 1) / 2
    r = t[:, 0] * radius
    w *= radius / 2
    # u_i = edge_i (r/R)^3 P_i^(0,6)(2r/R-1) is regular and orthonormal in dr.
    # P_i^(0,6)(1) = 1. The finite surface amplitude is free in the weak form.
    i = np.arange(order)
    edge = np.sqrt((2 * i + 7) / radius)
    p = eval_jacobi(i, 0, 6, x[:, None])
    dp = np.zeros_like(p)
    dp[:, 1:] = (i[1:] + 7) * eval_jacobi(i[1:] - 1, 1, 7, x[:, None])
    u = edge * t**3 * p
    du = edge * t**2 * (3 * p + t * dp) / radius
    norm = (u.T * w) @ u
    kinetic = (du.T * w) @ du + (u.T * (6 * w / r**2)) @ u
    coulomb = (u.T * (w / r)) @ u

    a = widths[:, None]
    g = np.sqrt(16 * a**3.5 / (15 * np.sqrt(np.pi))) * r**3 * np.exp(-a * r**2 / 2)
    root = np.sqrt(w * np.exp(-0.5 * (r / sigma) ** 2))
    coef, _, rank, _ = np.linalg.lstsq((g * root).T, u * root[:, None], rcond=rcond)
    return norm, kinetic, coulomb, edge, coef, rank


def outgoing(radius, energies):
    """Outgoing ℓ=2 logarithmic derivatives for p+t and n+³He in fm⁻¹."""
    if not radius > 0:
        raise ValueError("expected a positive radius")
    energies = np.asarray(energies, dtype=float)
    slope = fb.outgoing(radius, energies)
    k2 = energies / fb.KAPPA[1:]
    b = fb.CHARGE[1:] / fb.KAPPA[1:]
    # Coulomb raising relation for reduced waves
    # H_l ∝ [l/r + b/(2l) - d/dr] H_{l-1}. Apply twice, including b=0.
    for ell in (1, 2):
        q = b / (2 * ell)
        a = ell / radius + q
        slope = (k2 + q**2) / (a - slope) - a
    return slope


def dd_limit(radius):
    """Real log derivative of √r K₅(2√(br)) at the ℓ=2 dd threshold in fm⁻¹."""
    if not radius > 0:
        raise ValueError("expected a positive radius")
    b = fb.CHARGE[0] / fb.KAPPA[0]
    z = 2 * np.sqrt(b * radius)
    return float(-2 / radius - np.sqrt(b / radius) * kve(4, z) / kve(5, z))


def dd_slope(radius, energy_mev):
    """Real part of the ℓ=2 outgoing dd log derivative in fm⁻¹, tested to 100 eV.

    The near-threshold approximation discards the tiny elastic dd outgoing
    current. The real shift retains its energy dependence. Use the rotated
    Tricomi integral for W_{−iη,5/2}(−2ikr), with y = 2kr, z = u − iy.
    Up to an r-independent constant, the reduced outgoing wave is

        exp(ikr) r⁻² ∫ du exp(−u − iη log(z/u)) u² z².

    The real shift follows by differentiating inside this integral. Evaluate
    η = b/(2k) only in the combination ηy = br to keep the zero-energy limit.
    """
    energy = np.asarray(energy_mev, dtype=float)
    if (
        not np.isfinite(radius)
        or radius <= 0
        or not np.isfinite(energy).all()
        or np.any(energy < 0)
    ):
        raise ValueError("expected a positive radius and nonnegative dd energy")
    if not np.any(energy):
        return np.full_like(energy, dd_limit(radius))[()]
    b = fb.CHARGE[0] / fb.KAPPA[0]
    k = np.sqrt(energy / fb.KAPPA[0])

    # Integrate u=t² over 0<t<8. The omitted tail decays as u⁴ exp(−u).
    x, w = roots_legendre(128)
    t = 4 * (1 + x)
    u = t**2
    y = 2 * radius * k[..., None]
    z = u - 1j * y
    s = y / u
    v = np.divide(
        np.arctan(s) + 0.5j * np.log1p(s**2),
        s,
        out=np.ones_like(s, dtype=complex),
        where=s > 0,
    )
    integrand = (8 * t * w * u**2) * z * np.exp(-u - (b * radius / u) * v)
    ratio = integrand.sum(axis=-1) / (integrand * z).sum(axis=-1)
    return -2 / radius + ((-b - 4j * k) * ratio).real
