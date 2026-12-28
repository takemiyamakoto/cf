"""Long-wavelength screening proxy for a periodic local density of states.

The field is a local intraband approximation to the induced density.
See docs/localfield.md for the order of limits and the discrete variational bound.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.fft import fftfreq, irfftn, rfftfreq, rfftn

from .pair import _COULOMB


def _symbol(shape, cell_a):
    """Real FFT symbol of -∇² on a lattice whose direct vectors are rows."""
    reciprocal = 2 * np.pi * np.linalg.inv(cell_a)
    metric = reciprocal.T @ reciprocal
    size = (*shape[:2], shape[2] // 2 + 1)
    g2 = np.zeros(size)
    mixed = []
    for i, n in enumerate(shape):
        freq = (rfftfreq if i == 2 else fftfreq)(n, d=1.0 / n)
        axis = [1, 1, 1]
        axis[i] = -1
        g2 += metric[i, i] * freq.reshape(axis) ** 2
        # ±N/2 represent the same samples. Average their independent signs,
        # retaining the square but cancelling any mixed term on this plane.
        if n % 2 == 0:
            freq[n // 2] = 0.0
        mixed.append(freq.reshape(axis))
        for j in range(i):
            g2 += 2 * metric[i, j] * mixed[i] * mixed[j]
    return g2


def _dot(a, b):
    return float(np.einsum("ijk,ijk->", a, b))


def _pcg(k2, mean, g2, rtol, maxiter):
    # M = -∇² + mean, A = M + difference. Start at uniform 1/mean.
    # Keep the correction separate to keep the constant out of the FFT.
    difference = k2 - mean
    r = -difference / mean
    correction = np.zeros_like(k2)
    inverse = 1 / (g2 + mean)
    target = r.size * (0.8 * rtol) ** 2
    count = 0
    previous_rz = None
    while _dot(r, r) > target:
        if count >= maxiter:
            raise ArithmeticError("periodic screening failed to converge")
        z = irfftn(rfftn(r, workers=1) * inverse, s=r.shape, workers=1)
        rz = _dot(r, z)
        if previous_rz is None:
            p = z
            mp = r.copy()
        else:
            beta = rz / previous_rz
            p *= beta
            p += z
            mp *= beta
            mp += r
        # M p_new = r + beta M p_old saves a forward and inverse FFT per step.
        ap = mp + difference * p
        denominator = _dot(p, ap)
        if not (denominator > 0 and rz > 0):
            raise ArithmeticError("lost positive definiteness in periodic screening")
        alpha = rz / denominator
        correction += alpha * p
        r -= alpha * ap
        previous_rz = rz
        count += 1

    # Verify the equation directly, independently of the recurrence for M p.
    u = 1 / mean + correction
    laplacian = irfftn(g2 * rfftn(correction, workers=1), s=r.shape, workers=1)
    err = laplacian + k2 * u - 1
    residual = math.sqrt(_dot(err, err) / err.size)
    if not residual <= rtol:
        raise ArithmeticError(f"periodic screening true residual {residual:.3g} exceeds tolerance")
    return u, count, residual


def screen(ldos, cell_a, *, rtol=1e-10, maxiter=256) -> dict:
    """Solve (-∇² + 4π C ldos) u = 1 on a periodic, fractional-coordinate grid.

    Supply states/(eV Å³), including spin, and real-space lattice rows in Å.
    Each axis spans one period without repeating its endpoint. Lengths are in Å.
    """
    field = np.asarray(ldos)
    cell = np.asarray(cell_a)
    if np.iscomplexobj(field) or np.iscomplexobj(cell):
        raise ValueError("supply a real LDOS and cell")
    field = np.asarray(field, dtype=float, order="C")
    cell = np.asarray(cell, dtype=float)
    if field.ndim != 3 or not field.size or not np.isfinite(field).all() or field.min() < 0:
        raise ValueError("supply a nonnegative finite 3D LDOS")
    if cell.shape != (3, 3) or not np.isfinite(cell).all() or np.linalg.matrix_rank(cell) != 3:
        raise ValueError("supply three independent finite lattice vectors")
    if not (0 < rtol < 1 and type(maxiter) is int and maxiter > 0):
        raise ValueError("invalid solver settings")
    k2 = (4 * np.pi * _COULOMB) * field
    mean = float(k2.mean())
    if not (mean > 0 and math.isfinite(mean)):
        raise ValueError("a finite positive mean LDOS is required")
    g2 = _symbol(field.shape, cell)
    u, count, residual = _pcg(k2, mean, g2, rtol, maxiter)
    length = math.sqrt(float(u.mean()))
    uniform = 1 / math.sqrt(mean)
    if not math.isfinite(length) or length < (1 - rtol) * uniform:
        raise ArithmeticError("periodic screening violates the uniform variational bound")
    return {
        "localfield_a": length,
        "uniform_a": uniform,
        "ratio_to_uniform": length / uniform,
        "iterations": count,
        "residual": residual,
        "mode_balance_error": float(abs(np.mean(k2 * u) - 1)),
        "mean_ldos": float(field.mean()),
    }
