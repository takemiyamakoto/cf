"""Regular Jacobi waves on a finite interval and a full-space Gaussian projection."""

import math
from functools import lru_cache

import mpmath
import numpy as np

from . import four_body as fb
from . import tensor_radial as radial


def _free(channel, ell, order, radius):
    """Exact Jacobi weak forms, in physical fm and MeV."""
    a = ell + 1
    b = 2 * a
    n = np.arange(order)
    edge = np.sqrt((2 * n + b + 1) / radius)
    # Write P_i(t) = P_i^(0,b)(2t-1). Orthogonality has weight t^b.
    # For i >= j only P_j(0) survives in integral t^(b-1) P_i P_j.
    # The remaining moment is (-1)^i / (b * binom(i+b, i)).
    c = np.array([(-1) ** i * math.comb(i + b, i) for i in range(order)], float)
    i = np.maximum.outer(n, n)
    j = np.minimum.outer(n, n)
    ratio = c[j] / c[i]
    coulomb = ratio / b
    # Integrate u_i' u_j' by parts. The centrifugal term cancels the
    # derivative of t^a twice. Keep the surface term a+P_j'(1) and the
    # sole surviving interior term -b P_j'(0) times the same moment.
    kinetic = a + j * (j + b + 1) * (1 + ratio / (b + 1))
    k = np.outer(edge, edge) * (fb.KAPPA[channel] * kinetic / radius + fb.CHARGE[channel] * coulomb)
    return np.eye(order), k, edge


@lru_cache(maxsize=16)
def _coefficients(b, order):
    """Exact integer coefficients of the shifted Jacobi polynomials."""
    return tuple(
        tuple((-1) ** (i - k) * math.comb(i, k) * math.comb(i + b + k, i) for k in range(i + 1))
        for i in range(order)
    )


def _moments(mp, z, count):
    """Integrals of t^n exp(-z t²) on [0,1]. Recur down to avoid subtraction."""
    values = [None] * count
    for n in (count - 1, count - 2):
        s = mp.mpf(n + 1) / 2
        values[n] = mp.gammainc(s, 0, z) / (2 * z**s)
    tail = mp.exp(-z)
    for n in range(count - 3, -1, -1):
        values[n] = (2 * z * values[n + 2] + tail) / (n + 1)
    return values


@lru_cache(maxsize=64)
def _projector(widths, ell, order, radius, form):
    b = 2 * ell + 2
    polynomial = _coefficients(b, order)
    # The one-norm of the coefficients bounds amplification of absolute
    # moment errors. Reserve another 28 digits after applying the inverse Gram.
    growth = len(str(sum(map(abs, polynomial[-1]))))
    mp = mpmath.mp.clone()
    mp.dps = growth + 44
    for _ in range(5):
        w = tuple(mp.mpf(x) for x in widths)
        power = mp.mpf(ell) + mp.mpf("1.5")
        kappa, charge, shift = map(mp.mpf, form)
        ratio = mp.gamma(power - mp.mpf("0.5")) / mp.gamma(power)

        def overlap(x, y):
            mass = (2 * mp.sqrt(x * y) / (x + y)) ** power
            kinetic = (b + 1) * x * y / (x + y)
            coulomb = ratio * mp.sqrt((x + y) / 2)
            return mass * (shift + kappa * kinetic + charge * coulomb)

        gram = mp.matrix([[overlap(x, y) for y in w] for x in w])
        try:
            inverse = mp.inverse(gram)
        except ZeroDivisionError:
            mp.dps *= 2
            continue
        loss = int(mp.ceil(mp.log10(mp.mnorm(gram, "inf") * mp.mnorm(inverse, "inf"))))
        needed = growth + loss + 28
        if mp.dps >= needed:
            break
        mp.dps = needed + 8
    else:
        raise ArithmeticError("could not resolve Gaussian overlap matrix")

    r = mp.mpf(radius)
    edges = [mp.sqrt((2 * i + b + 1) / r) for i in range(order)]
    cross = mp.matrix(len(w), order)
    for p, x in enumerate(w):
        norm = mp.sqrt(2 * x**power / mp.gamma(power)) * r ** (ell + 2)
        z = x * r**2 / 2
        moments = _moments(mp, z, order + b + 2)
        # Integrate the derivative onto the Gaussian. The centrifugal
        # singularity cancels and the remaining endpoint is κ g'(R) u_i(R).
        constant = shift + kappa * (b + 1) * x
        quadratic = kappa * x**2 * r**2
        point = charge / r
        integrals = [
            constant * moments[n] - quadratic * moments[n + 2] + point * moments[n - 1]
            for n in range(b, order + b)
        ]
        surface = kappa * mp.exp(-z) * ((ell + 1) / r**2 - x)
        for i, coef in enumerate(polynomial):
            cross[p, i] = norm * edges[i] * (mp.fdot(coef, integrals[: i + 1]) + surface)
    result = np.array((inverse * cross).tolist(), dtype=float)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite Gaussian projection")
    return result


def _inputs(widths, channel, ell, order, radius):
    widths = radial._check(widths, channel, ell)
    if (
        not isinstance(order, (int, np.integer))
        or isinstance(order, bool)
        or order < 1
        or not math.isfinite(radius)
        or radius <= 0
        or len(set(widths)) != len(widths)
    ):
        raise ValueError("expected distinct widths, positive integer order and finite radius")
    return tuple(map(float, widths)), int(channel), int(ell), int(order), float(radius)


def _columns(widths, ell, order, radius, form):
    # Increasing the polynomial order only appends columns to L.
    block = 1 << (order - 1).bit_length()
    projection = _projector(widths, ell, block, radius, form)
    return projection[:, :order].copy()


def project(widths, channel, ell, order, radius=40.0):
    """Return mass, weak Hamiltonian without threshold, edge values, and L.

    Column i of L contains the full-domain L² projection of the reduced
    radial function u_i, continued by zero beyond radius, onto normalized
    Gaussians r^(ell+1) exp(-width*r²/2). The Gram matrix extends to infinity.
    Only the cross integrals stop at the free boundary.
    """
    widths, channel, ell, order, radius = _inputs(widths, channel, ell, order, radius)
    projection = _columns(widths, ell, order, radius, (0.0, 0.0, 1.0))
    return (*_free(channel, ell, order, radius), projection)


def energy_project(widths, channel, ell, order, shift, radius=40.0):
    """Project in the shifted radial energy form, with shift in MeV.

    The Gaussian Gram matrix uses [0, infinity). The cross form uses ordinary
    first derivatives on [0,R] with no jump at R. Pass the total channel shift.
    """
    widths, channel, ell, order, radius = _inputs(widths, channel, ell, order, radius)
    if not math.isfinite(shift) or shift <= 0:
        raise ValueError("expected a positive finite energy shift")
    form = (float(fb.KAPPA[channel]), float(fb.CHARGE[channel]), float(shift))
    return _columns(widths, ell, order, radius, form)
