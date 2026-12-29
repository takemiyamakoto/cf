"""Test the interior Gaussian basis against exact uncoupled radial solutions."""

import math

import mpmath
import numpy as np

from . import four_body as fb
from .spinor_study import radial_widths

EXTRA = (15.0, 22.0, 36.0)


def _moments(mp, z):
    """Integrals of x^n exp(-z*x²) on [0,1], up to n=8 for D waves."""
    # Reverse the recurrence if z is small to avoid loss in the subtraction.
    end = mp.exp(-z)
    if z < 1:
        moments = [mp.zero] * 9
        for n in (7, 8):
            p = mp.mpf(n + 1) / 2
            moments[n] = mp.gammainc(p, 0, z) / (2 * z**p)
        for n in range(6, -1, -1):
            moments[n] = (2 * z * moments[n + 2] + end) / (n + 1)
    else:
        moments = [mp.sqrt(mp.pi / z) * mp.erf(mp.sqrt(z)) / 2, (1 - end) / (2 * z)]
        for n in range(7):
            moments.append(((n + 1) * moments[n] - end) / (2 * z))
    return moments


def _forms(mp, widths, s, ell, moments):
    a = ell + 1
    p = a + mp.mpf("0.5")
    scale = [mp.sqrt(2 * w**p / mp.gamma(p)) for w in widths]
    edge = [c * s**a * mp.exp(-w * s**2 / 2) for c, w in zip(scale, widths, strict=True)]
    mass, kinetic, point = np.empty((3, len(widths), len(widths)), dtype=object)
    for i, u in enumerate(widths):
        for j, v in enumerate(widths[: i + 1]):
            m = moments[i][j]
            c = scale[i] * scale[j]
            mass[i, j] = mass[j, i] = c * m[2 * a]
            point[i, j] = point[j, i] = c * m[2 * a - 1]
            kinetic[i, j] = kinetic[j, i] = c * (
                a * (2 * a - 1) * m[2 * a - 2] - a * (u + v) * m[2 * a] + u * v * m[2 * a + 2]
            )
    return mass, kinetic, point, np.array(edge, dtype=object)


def _regular(mp, ell, kappa, charge, energy, radius):
    """Return u/(κ u') for the regular solution, including the zero-energy limit."""
    # Work in x=r/radius. For u=x^(ell+1) sum(c_n x^n), set c_0=1.
    b = charge * radius / kappa
    k2 = energy * radius**2 / kappa
    a = ell + 1
    previous, current = mp.zero, mp.one
    u, du = mp.one, mp.mpf(a)
    small = 0
    for n in range(1, 4 * mp.dps + 100):
        coef = (b * current - k2 * previous) / (n * (n + 2 * ell + 1))
        previous, current = current, coef
        u += coef
        du += (n + a) * coef
        small = small + 1 if abs((n + a) * coef) <= mp.eps else 0
        if small >= 4:
            return radius * u / (kappa * du)
    raise ArithmeticError("radial series failed to converge")


def _prefixes(mp, a, start, *, positive):
    """Symmetric bordering after a pivoted inverse of the initial block."""
    if positive:
        mp.cholesky(mp.matrix(a[:start, :start].tolist()))
    b = np.array(mp.inverse(mp.matrix(a[:start, :start].tolist())).tolist(), dtype=object)
    yield b
    for i in range(start, len(a)):
        x = b @ a[:i, i]
        pivot = a[i, i] - a[i, :i] @ x
        if positive and pivot <= 0:
            raise ArithmeticError("nonpositive free Gram matrix")
        c = np.empty((i + 1, i + 1), dtype=object)
        c[i, i] = 1 / pivot
        c[i, :i] = c[:i, i] = -x / pivot
        c[:i, :i] = b + np.outer(x, x) / pivot
        b = c
        yield b


def _norm(a):
    return np.max(abs(a).sum(axis=1))


def scan(release, radii=range(22, 33), extra=EXTRA, digits=50, *, energy_ev=0.0):
    """Compare free surface G for all three partitions, in S and outgoing D waves.

    The release pair is (proton branch, neutron branch) in MeV. Extra widths
    are specified as Gaussian lengths in fm. Each prefix retains all 15
    original lengths. Results are rounded to binary64 only for reporting.
    """
    if not isinstance(digits, int) or digits < 30:
        raise ValueError("expected at least 30 digits")
    release, radii, extra = tuple(release), tuple(radii), tuple(extra)
    if len(release) != 2 or not radii or not 0 <= energy_ev <= 100:
        raise ValueError("expected two releases, radial joins and energy in 0–100 eV")
    if not all(math.isfinite(x) and x > 0 for x in (*release, *radii, *extra)):
        raise ValueError("expected finite positive scales")
    base = radial_widths()
    widths = np.r_[base, 1.0 / np.asarray(extra, float) ** 2]
    if len(set(widths)) != len(widths):
        raise ValueError("repeated Gaussian length")
    mp = mpmath.mp.clone()
    mp.dps = digits + 25
    w = tuple(mp.mpf(float(x)) for x in widths)
    start = len(base)
    result = []
    for value in radii:
        s = mp.mpf(float(value))
        moments = [
            [
                [x * s ** (n + 1) for n, x in enumerate(_moments(mp, (u + v) * s**2 / 2))]
                for v in w[: i + 1]
            ]
            for i, u in enumerate(w)
        ]
        for ell in (0, 2):
            mass, kinetic, point, edge = _forms(mp, w, s, ell, moments)
            conditions = [
                1 / (_norm(inverse) * _norm(mass[:i, :i]))
                for i, inverse in enumerate(_prefixes(mp, mass, start, positive=True), start)
            ]
            for ch in (1, 2) if ell else (0, 1, 2):
                energy = mp.mpf(float(energy_ev)) / 10**6
                if ch:
                    energy += mp.mpf(float(release[ch - 1]))
                kappa, charge = (mp.mpf(float(x[ch])) for x in (fb.KAPPA, fb.CHARGE))
                exact = _regular(mp, ell, kappa, charge, energy, s)
                matrix = kinetic * kappa + point * charge - mass * energy
                solutions = _prefixes(mp, matrix, start, positive=False)
                for i, inverse in enumerate(solutions, start):
                    g = edge[:i] @ (inverse @ edge[:i])
                    result.append(
                        dict(
                            split_fm=float(s),
                            opened=i,
                            channel=ch,
                            ell=ell,
                            energy_ev=float(energy_ev),
                            relative_energy_mev=float(energy),
                            norm_rcond_inf=float(conditions[i - start]),
                            regular_g=float(exact),
                            gaussian_g=float(g),
                            relative_error=float(abs(g / exact - 1)),
                        )
                    )
    return result
