"""Flux through a finite nuclear surface, with a fixed outer bound-state amplitude."""

from __future__ import annotations

import math

import numpy as np
from scipy import constants as sc
from scipy.linalg.lapack import dpttrf

from . import pair

_FM_A = sc.femto / sc.angstrom
# The probability density |u|² is per Å and the derivative is per fm.
_LOG_SPEED = math.log(sc.hbar / (pair._MU * sc.angstrom * sc.femto))
_LN10 = math.log(10.0)


def _first_step(h, f0, fm, value, slope):
    """One RK4 step for v'' = f v, returning v(h)."""
    a = f0 * value
    b = fm * (value + h * slope / 2)
    c = fm * (value + h * slope / 2 + h * h * a / 4)
    return value + h * slope + h * h * (a + b + c) / 6


def _log_product(diagonal):
    """Product of Numerov ratios as the determinant of a tridiagonal matrix."""
    pivots, _, info = dpttrf(
        diagonal, -np.ones(len(diagonal) - 1), overwrite_d=True, overwrite_e=True
    )
    if info:
        raise ArithmeticError("nonpositive transfer pivot")
    return float(np.log(pivots).sum())


def _columns(surface, energy, radius_fm, match_a, dx_a):
    """Logs of the two columns taking u(R), du/dr_fm(R) to u(M)."""
    r0 = radius_fm * _FM_A
    if not 0 < r0 < match_a:
        raise ValueError("the channel radius must lie inside the matching point")
    length = math.log(match_a / r0)

    def coefficient(r):
        return 0.25 + r**2 * (surface(r) - energy) / pair._KINETIC

    # t = ln(r/R), v = exp(-t/2) u. Avoid any sampling inside R.
    k = math.sqrt(np.max(coefficient(np.geomspace(r0, match_a, 100))))
    n = max(4, math.ceil(length * max(250, k / 0.04) * max(1.0, 0.002 / dx_a)))
    h = length / n
    r = np.geomspace(r0, match_a, n + 1)
    f = coefficient(r)
    z = (h * h / 12) * f
    if not np.isfinite(z).all() or z.min() < 0 or z.max() >= 1:
        raise ArithmeticError("invalid mesh or non-forbidden radial segment")
    fm = float(coefficient(np.array([r0 * math.exp(h / 2)]))[0])
    # v(0) = u(R), v'(0) = R u'(R) - u(R)/2, with R in fm.
    first_p = _first_step(h, f[0], fm, 1.0, -0.5)
    first_q = _first_step(h, f[0], fm, 0.0, radius_fm)
    # w=(1-z)v. For Q, w(0)=0, so the first ratio starts at w(2)/w(1).
    diagonal = (2 + 10 * z[:-1]) / (1 - z[:-1])
    diagonal[0] = (1 - z[1]) * first_p / (1 - z[0])
    end = 0.5 * length - math.log1p(-z[-1])
    q = end + math.log((1 - z[1]) * first_q) + _log_product(diagonal[1:].copy())
    p = end + math.log1p(-z[0]) + _log_product(diagonal)
    return p, q


def transport(s, surface, radius_fm):
    """Return natural logs of |u(M)| [Å⁻¹ᐟ²], P [1] and Q [fm], one per level.

    The spectrum fixes the amplitudes near each inner turning point. The
    two-column transfer uses no origin amplitudes or reaction parameters.
    """
    if not math.isfinite(radius_fm) or radius_fm <= 0:
        raise ValueError("need a finite positive channel radius in fm")
    j = np.argmax(s.potential_ev[None, :] < s.energies_ev[:, None], axis=1) - 1
    if np.any(j < 1):
        raise ArithmeticError("unresolved inner turning point")
    amplitude = np.abs(s.psi[np.arange(len(j)), j])
    if not np.isfinite(amplitude).all() or np.any(amplitude <= 0):
        raise ArithmeticError("invalid amplitude near the inner turning point")
    columns = [
        _columns(surface, e, radius_fm, m, s.dx_a)
        for e, m in zip(s.energies_ev, s.x_a[j], strict=True)
    ]
    lp, lq = np.array(columns).T
    return np.log(amplitude), lp, lq


def log10_flux(transfer, L, beta):
    """Log10 of the partial inward flux per second for L=u'/u and beta in fm⁻¹.

    L contains the total absorptive part. The nonnegative loss attributed
    to this branch must be at most -Im(L). Zero loss gives -infinity.
    """
    lu, lp, lq = transfer
    L = np.asarray(L, dtype=complex)
    beta = np.asarray(beta, dtype=float)
    if (
        not np.isfinite(L).all()
        or not np.isfinite(beta).all()
        or np.any(beta < 0)
        or np.any(beta > -L.imag * (1 + 1e-12))
    ):
        raise ValueError("need passive L and partial loss between zero and -Im(L)")
    denominator = np.abs(L + np.exp(lp - lq))
    if np.any(denominator == 0.0):
        raise ArithmeticError("singular boundary match")
    with np.errstate(divide="ignore"):
        return (_LOG_SPEED + 2 * (lu - lq - np.log(denominator)) + np.log(beta)) / _LN10


def log10_bound(transfer):
    """Log10 rate ceiling per second for passive L with Re(L) >= 0 only."""
    lu, lp, lq = transfer
    return (_LOG_SPEED + 2 * lu - math.log(2) - lp - lq) / _LN10
