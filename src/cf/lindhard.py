"""Sensitivity of a vibrational pair to a nonlocal static screening model.

Use the shape of the zero-temperature 3-D Lindhard response at fixed
long-wavelength susceptibility. See docs/lindhard.md for the limitations
of this isotropic extrapolation of a crystal's response.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import roots_legendre

from . import pair


def _shape(x: np.ndarray) -> np.ndarray:
    """Lindhard shape at x=q/(2*kF), normalized to unity at zero."""
    x = np.asarray(x, dtype=float)
    out = np.full_like(x, 0.5)
    middle = (x > 0) & (x != 1) & (x < 10)
    t = x[middle]
    out[middle] += (1 - t * t) / (4 * t) * np.log1p(2 * np.minimum(t, 1) / abs(1 - t))
    out[x == 0] = 1.0
    # Avoid cancellation of two terms of order one in the ultraviolet.
    large = x >= 10
    z = 1 / x[large] ** 2
    out[large] = np.polynomial.polynomial.polyval(
        z, [0.0, *(1 / ((2 * n - 1) * (2 * n + 1)) for n in range(1, 9))]
    )
    return out


def _scales(screening_a: float, kf_inv_a: float):
    """Rescale q to keep the asymptotic subtraction well conditioned."""
    if not math.isfinite(screening_a) or not 0.01 <= screening_a <= 10:
        raise ValueError("screening_a must be in [0.01, 10]")
    if not math.isfinite(kf_inv_a) or not 0.01 <= kf_inv_a <= 20:
        raise ValueError("kf_inv_a must be in [0.01, 20]")
    kappa = 1 / screening_a
    cusp = 2 * kf_inv_a
    scale = max(cusp, math.sqrt(cusp * kappa))
    return scale, cusp / scale, (kappa / scale) ** 2


@lru_cache(maxsize=16)
def _gauss(n: int):
    x, w = roots_legendre(n)
    return (x + 1) * 0.5, w * 0.5


def _rule(cusp, alpha, y_max, cutoff=20.0, order=20):
    """Nodes and residual weights in x=q/scale, plus analytic tail coefficients."""
    # Split at the Kohn anomaly. Cubic maps make its log derivative integrable
    # to high precision. Increase resolution for large Fourier arguments and
    # narrow forward peaks at small kappa.
    n = max(64, math.ceil(2 * cusp * y_max + 16), math.ceil(6 * math.sqrt(cusp / math.sqrt(alpha))))
    t, w = _gauss(n)
    width = cusp * t**3
    two_sides = cusp + np.r_[-width, width]
    jacobian = 3 * cusp * t * t * w
    panels = math.ceil((cutoff - 2 * cusp) * max(1.0, y_max / (0.9 * order)))
    step = (cutoff - 2 * cusp) / panels
    t, w = _gauss(order)
    x = np.r_[two_sides, 2 * cusp + step * (np.arange(panels)[:, None] + t).ravel()]
    weights = np.r_[jacobian, jacobian, np.tile(step * w, panels)]
    z = alpha * _shape(x / cusp)
    fraction = z / (x * x + z)  # 1 - 1/epsilon
    # Remove the q^-4, q^-6 and q^-8 terms using exactly transformable
    # functions (1+x^2)^-n. Only the O(q^-10) remainder is cut off.
    a = alpha * cusp**2 / 3
    b = alpha * cusp**4 / 15
    c = alpha * cusp**6 / 35 - a * a
    coeff = np.array([a, b + 2 * a, c + 3 * b + 3 * a])
    p = 1 / (1 + x * x)
    remainder = fraction - p * p * (coeff[0] + p * (coeff[1] + p * coeff[2]))
    return x, weights * remainder * (2 / np.pi), coeff


# For p_n=(1+x²)^(-n), (2/π)∫ p_n sin(xy)/x dx = 1 - exp(-y) P_n(y).
_POLY = np.array([[1, 1 / 2, 0, 0], [1, 5 / 8, 1 / 8, 0], [1, 11 / 16, 3 / 16, 1 / 48]])


def _at_origin(weights, coeff):
    return float(weights.sum() + coeff @ (1 - _POLY[:, 1]))


def contact_shift_ev(screening_a: float, kf_inv_a: float) -> float:
    """Positive short-range reduction lim(C/r - W(r)) in eV before trap matching."""
    scale, cusp, alpha = _scales(screening_a, kf_inv_a)
    _, weights, coeff = _rule(cusp, alpha, 0.0)
    return pair._COULOMB * scale * _at_origin(weights, coeff)


def _reduction(distance, screening, kf, *, cutoff=20.0, order=20, dy=0.035):
    """Spline of B(r)=C/r-W(r), including its finite limit at zero."""
    scale, cusp, alpha = _scales(screening, kf)
    ymax = scale * distance
    x, weights, coeff = _rule(cusp, alpha, ymax, cutoff, order)
    r = np.linspace(0, distance, 1 + max(32, math.ceil(ymax / dy)))
    y = scale * r[1:]
    # S(y) = r B(r)/C. Evaluate the residual Fourier integral in chunks.
    p = coeff @ _POLY
    poly = np.polynomial.polynomial
    s = p[0] - np.exp(-y) * poly.polyval(y, p)
    w = weights / x
    block = max(1, 262144 // len(x))
    for i in range(0, len(y), block):
        phase = y[i : i + block, None] * x
        s[i : i + block] += np.sin(phase, out=phase) @ w
    # Exact endpoint second derivative of S/y, with the same quadrature.
    p1 = poly.polyder(p)
    p2 = poly.polyder(p1)
    f, f1, f2 = (math.exp(-ymax) * poly.polyval(ymax, t) for t in (p, p1, p2))
    ds = f - f1 + np.cos(x * ymax) @ weights
    dds = -f + 2 * f1 - f2 - np.sin(x * ymax) @ (weights * x)
    curvature = (dds - 2 * (ds - s[-1] / ymax) / ymax) / ymax
    values = pair._COULOMB * scale * np.r_[_at_origin(weights, coeff), s / y]
    return CubicSpline(
        r, values, bc_type=((1, 0.0), (2, pair._COULOMB * scale**3 * curvature)), extrapolate=False
    )


def _trap(distance, quantum, screening, kf, **quadrature):
    reduction = _reduction(distance, screening, kf, **quadrature)
    c = pair._COULOMB
    w0 = c / distance - reduction(distance)
    w1 = -c / distance**2 - reduction(distance, 1)
    w2 = 2 * c / distance**3 - reduction(distance, 2)
    spring = quantum**2 / (4 * pair._KINETIC)

    def potential(r):
        dr = r - distance
        v = spring * dr**2
        inside = dr < 0
        x = r[inside]
        delta = dr[inside]
        correction = c / x - reduction(x) - (w0 + delta * (w1 + 0.5 * delta * w2))
        # Friedel oscillations can make this difference negative. Clipping
        # it would modify the short-range potential being tested.
        v[inside] += correction
        return v

    return potential


def solve(
    distance_a: float,
    quantum_mev: float,
    screening_a: float,
    kf_inv_a: float,
    levels: int = 40,
    *,
    dx_a: float = 0.003,
) -> pair.Spectrum:
    """Solve a pair model with a matched small-q static Lindhard response.

    screening_a = 1/kappa in Å and kf_inv_a = kF in inverse Å. Treat kF as
    an independent shape scale, not a second estimate of kappa.
    """
    for name, value, lower, upper in (
        ("distance_a", distance_a, 0.3, 10.0),
        ("quantum_mev", quantum_mev, 5, 500),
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
    if dx_a * math.sqrt(2 * levels * quantum / pair._KINETIC) > 0.4:
        raise ValueError("mesh too coarse for requested levels, reduce dx_a")
    potential = _trap(distance_a, quantum, screening_a, kf_inv_a)
    if potential(np.arange(dx_a, distance_a, dx_a)).min() < -1e-10:
        raise ArithmeticError("screened potential has a lower minimum away from the input site")
    return pair._states(potential, distance_a, quantum, levels, dx_a)
