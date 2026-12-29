"""High-precision analytic Gaussian tail and outer-element corrections."""

import math
from functools import lru_cache

import mpmath
import numpy as np

from . import four_body as fb
from . import tensor_radial as radial

DIGITS = 50


def _outer(mp, split, radius, num):
    """Return lower triangle of the mass, derivative, 1/r and 1/r² forms."""
    # The forward recurrence for Q_n can amplify errors by (u+sqrt(u²-1))^(2n).
    growth = (math.sqrt(radius) + math.sqrt(split)) ** 2 / (radius - split)
    with mp.extradps(10 + math.ceil(2 * (num + 1) * math.log10(growth))):
        s, r = mp.mpf(split), mp.mpf(radius)
        d = r - s
        u = (r + s) / d
        p, dp = [mp.one, u], [mp.zero, mp.one]
        q0, dq0 = mp.log(r / s) / 2, -(d**2) / (4 * r * s)
        q, dq = [q0, u * q0 - 1], [dq0, q0 + u * dq0]
        for i in range(1, num):
            for v, dv in ((p, dp), (q, dq)):
                v.append(((2 * i + 1) * u * v[i] - i * v[i - 1]) / (i + 1))
                dv.append(((2 * i + 1) * (v[i] + u * dv[i]) - i * dv[i - 1]) / (i + 1))

        # For i >= j the integral of P_i P_j / (x+u) is 2(-1)^(i+j) Q_i P_j.
        # Differentiate in u for the inverse-square integral.
        a = np.empty((3, num + 1, num + 1), dtype=object)
        for i in range(num + 1):
            for j in range(i + 1):
                sign = 2 if (i + j) % 2 == 0 else -2
                a[:, i, j] = (
                    d / (2 * i + 1) if i == j else mp.zero,
                    sign * q[i] * p[j],
                    -2 * sign * (dq[i] * p[j] + q[i] * dp[j]) / d,
                )
                a[:, j, i] = a[:, i, j]
        # Column zero is the bridge (P0 - P1)/2. Others are P_i + P_(i-1).
        b = np.empty_like(a)
        b[:, :, 0] = (a[:, :, 0] - a[:, :, 1]) / 2
        b[:, :, 1:] = a[:, :, 1:] + a[:, :, :-1]
        a[:, 0, :] = (b[:, 0, :] - b[:, 1, :]) / 2
        a[:, 1:, :] = b[:, 1:, :] + b[:, :-1, :]
        # The derivative of P_i + P_(i-1) is the sum of (2k+1) P_k for k<i.
        derivative = [1 / d, -2 / d] + [4 * j**2 / d for j in range(1, num + 1)]
        return a, derivative


def _tails(mp, z, split):
    """Integrals from split to infinity of r^k exp(-z r²), k=0,...,8."""
    t = mp.sqrt(z)
    end = mp.exp(-z * split**2)
    values = [mp.sqrt(mp.pi) * mp.erfc(t * split) / (2 * t), end / (2 * z)]
    for i in range(7):
        values.append(((i + 1) * values[i] + split ** (i + 1) * end) / (2 * z))
    return values


@lru_cache(maxsize=8)
def _geometry(widths, split, radius, num):
    """Share geometric integrals across all charge and orbital sectors."""
    mp = mpmath.mp.clone()
    mp.dps = DIGITS
    outer, deriv = _outer(mp, split, radius, num)
    s = mp.mpf(split)
    a = tuple(mp.mpf(x) for x in widths)
    tails = [[_tails(mp, (v + w) / 2, s) for w in a[: i + 1]] for i, v in enumerate(a)]
    return mp, a, s, tails, outer, deriv


@lru_cache(maxsize=48)
def _correction(widths, ch, ell, split, radius, num):
    mp, a, s, tails, outer, deriv = _geometry(widths, split, radius, num)
    kappa, charge = mp.mpf(float(fb.KAPPA[ch])), mp.mpf(float(fb.CHARGE[ch]))
    power = ell + mp.mpf("1.5")
    norm = [mp.sqrt(2 * v**power / mp.gamma(power)) for v in a]
    at_split = [c * s ** (ell + 1) * mp.exp(-v * s**2 / 2) for c, v in zip(norm, a, strict=True)]
    ng = len(a)
    n = np.empty((ng + num, ng + num))
    h = np.empty_like(n)
    for i in range(len(n)):
        u = max(i - ng + 1, 0)
        for j in range(i + 1):
            v = max(j - ng + 1, 0)
            mass, coulomb, angular = outer[:, u, v]
            kin = deriv[0 if u == 0 else v + 1] + ell * (ell + 1) * angular
            if j < ng:
                weight = at_split[j] * (at_split[i] if i < ng else mp.one)
                mass, kin, coulomb = mass * weight, kin * weight, coulomb * weight
            if i < ng:
                t = tails[i][j]
                c = norm[i] * norm[j]
                mass -= c * t[2 * ell + 2]
                kin -= c * (
                    (ell + 1) * (2 * ell + 1) * t[2 * ell]
                    - (ell + 1) * (a[i] + a[j]) * t[2 * ell + 2]
                    + a[i] * a[j] * t[2 * ell + 4]
                )
                coulomb -= c * t[2 * ell + 1]
            n[i, j] = n[j, i] = float(mass)
            h[i, j] = h[j, i] = float(kappa * kin + charge * coulomb)
    if not (np.isfinite(n).all() and np.isfinite(h).all()):
        raise ArithmeticError("nonfinite radial correction")
    return n, h


def radial_interval(widths, ch, ell, split, num):
    """Replace the direct Gaussian tails by a continuous outer finite element."""
    from .expanded import RADIUS

    widths = radial._check(widths, ch, ell)
    if not 0 < split < RADIUS or not isinstance(num, (int, np.integer)) or num < 3:
        raise ValueError("invalid matching interval")
    n, h = _correction(tuple(map(float, widths)), int(ch), int(ell), float(split), RADIUS, int(num))
    return n.copy(), h.copy()
