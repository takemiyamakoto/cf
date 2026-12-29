"""Arbitrary-precision Coulomb transport outside a fixed microscopic region."""

from decimal import Context, Decimal, getcontext, localcontext
from functools import lru_cache

import mpmath
import numpy as np

from . import four_body as fb
from . import shifted

_GUARD = 16


def _context(digits):
    if not isinstance(digits, (int, np.integer)) or digits < 20:
        raise ValueError("expected at least 20 decimal digits")
    mp = mpmath.mp.clone()
    mp.dps = int(digits) + _GUARD
    return mp


def _radius(mp, radius):
    r = mp.mpf(radius)
    if not mp.isfinite(r) or r <= 0:
        raise ValueError("invalid radial surface")
    return r


def _channels(mp, j, release, energy):
    e = mp.mpf(energy)
    q = tuple(map(mp.mpf, release))
    if (
        not isinstance(j, (int, np.integer))
        or j not in (0, 2)
        or len(q) != 2
        or not all(mp.isfinite(x) and x > 0 for x in q)
    ):
        raise ValueError("expected J=0 or J=2 and two positive releases")
    if not mp.isfinite(e) or e < 0:
        raise ValueError("invalid collision energy")
    k = tuple(mp.mpf(float(x)) for x in fb.KAPPA)
    b = [mp.mpf(float(x)) / v for x, v in zip(fb.CHARGE, k, strict=True)]
    # Each tuple is (ell, kappa, charge/kappa, wave number squared).
    return [(0, k[0], b[0], e / k[0])] + [
        (int(j), k[i], b[i], (e + x) / k[i]) for i, x in enumerate(q, 1)
    ]


def _matrix(mp, values, n):
    a = mp.matrix(values.tolist() if hasattr(values, "tolist") else values)
    if a.rows != n or a.cols != n or any(not mp.isfinite(x) or x.imag for x in a):
        raise ValueError("invalid real surface matrix")
    if a != a.T:
        raise ValueError("expected symmetric surface matrix")
    return a


def _step(mp, channel, r, h):
    """Power series on 0<=x<=1, with physical radius r+h*x.

    The real and imaginary parts are the two independent solutions for
    (u, kappa u') equal to (1,0) and (0,1) at the initial point.
    """
    ell, kappa, b, k2 = channel
    v = h / r
    w = v * v
    mass = k2 * h * h
    q = b * h * v
    c0 = ell * (ell + 1) * w + q - mass
    c1 = v * (q - 2 * mass)
    c2 = -w * mass
    am2 = am1 = mp.zero
    a0, a1 = mp.one, mp.j * (h / kappa)
    u, du = a0 + a1, a1
    tiny = mp.eps * 10**5 * min(1, abs(h / kappa))
    small = 0
    for n in range(3 * mp.dps + 24):
        a2 = (-2 * v * n * (n + 1) * a1 + (c0 - w * n * (n - 1)) * a0 + c1 * am1 + c2 * am2) / (
            (n + 1) * (n + 2)
        )
        u += a2
        du += (n + 2) * a2
        small = small + 1 if abs(a2) * (n + 2) < tiny else 0
        if small >= 6:
            p = du * kappa / h
            return mp.matrix([[u.real, u.imag], [p.real, p.imag]])
        am2, am1, a0, a1 = am1, a0, a1, a2
    raise ArithmeticError("radial transfer series did not converge")


def _transfer(mp, channel, start, stop):
    r, end = _radius(mp, start), _radius(mp, stop)
    t = mp.eye(2)
    k = mp.sqrt(channel[3])
    # Stay inside the disk of analyticity and limit the phase per step.
    for _ in range(10000):
        if r == end:
            return t
        bound = min(r / 4, 2 / k) if k else r / 4
        new = end if abs(end - r) <= bound else r + mp.sign(end - r) * bound
        t = _step(mp, channel, r, new - r) * t
        r = new
    raise ArithmeticError("radial transport exceeded step budget")


def _outgoing(mp, channel, radius):
    """Outgoing logarithmic derivative using a Tricomi U ratio."""
    ell, _, b, k2 = channel
    k = mp.sqrt(k2)
    z = -2 * mp.j * k * radius
    a = ell + 1 + mp.j * b / (2 * k)
    c = a - 2 * ell - 1
    # Ratio z*U(a+1,2*ell+3,z)/U(a,2*ell+2,z). The neutral fraction
    # terminates at c+ell=0. Compare successive convergents by cross products.
    pp, qq = mp.one, mp.zero
    p, q = mp.one, mp.one
    tol = mp.eps * 10**5
    for n in range(100 * mp.dps):
        v = (c + n // 2 if n % 2 == 0 else a + 1 + n // 2) / z
        pp, p = p, p + v * pp
        qq, q = q, q + v * qq
        if p and (not v or abs(pp * q - qq * p) <= tol * abs(p * qq)):
            slope = mp.j * k + (ell + 1 - a * q / p) / radius
            if slope.imag > 0 and mp.isfinite(slope):
                return slope
            break
    raise ArithmeticError("outgoing Coulomb fraction did not converge")


def _products(j, seq):
    return list(seq[1:]) * (1 + int(j) // 2)


def _transport(mp, j, channels, start, stop, derivative):
    t = [_transfer(mp, ch, start, stop) for ch in channels]
    error = max(abs(a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0] - 1) for a in t)
    full = t[:1] + _products(j, t)
    a, b, c, d = (mp.diag([x[i, k] for x in full]) for i in (0, 1) for k in (0, 1))
    result = (c + d * derivative) * mp.inverse(a + b * derivative)
    asym = mp.mnorm(result - result.T, mp.inf) / max(1, mp.mnorm(result, mp.inf))
    if max(error, asym) > mp.mpf(10) ** (_GUARD - mp.dps):
        raise ArithmeticError("transfer lost Wronskian or reciprocity")
    return (result + result.T) / 2, t[0], error, asym


def transport(j, release, energy, start, stop, derivative, digits=50):
    """Map D=κu' for unit surface values from start to stop in fm.

    Both radii must lie in the point-Coulomb region. Energies are in MeV.
    The returned real mpmath matrix retains the internal guard digits.
    """
    mp = _context(digits)
    channels = _channels(mp, j, release, energy)
    d = _matrix(mp, derivative, 3 + j)
    return _transport(mp, j, channels, start, stop, d)[0]


def _react(mp, j, channels, radius, d):
    r = _radius(mp, radius)
    products = _products(j, channels)
    kappa = channels[0][1]
    slopes = [_outgoing(mp, ch, r) for ch in channels[1:]] * (1 + int(j) // 2)
    b = [s * ch[1] for ch, s in zip(products, slopes, strict=True)]
    amps = mp.lu_solve(d[1:, 1:] - mp.diag(b), -d[1:, 0])
    slope = (d[0, 0] + (d[0, 1:] * amps)[0]) / kappa
    flux = tuple(z.imag * abs(x) ** 2 / kappa for z, x in zip(b, amps, strict=True))
    total = mp.fsum(flux)
    residual = abs(slope.imag + total)
    if not mp.isfinite(total) or residual > mp.mpf(10) ** (_GUARD - mp.dps) * total:
        raise ArithmeticError("violation of outgoing current conservation")
    return slope, flux, tuple(amps)


def react(j, release, energy, radius, derivative, digits=50):
    """Return entrance slope, partial currents and amplitudes for u_dd(radius)=1."""
    mp = _context(digits)
    channels = _channels(mp, j, release, energy)
    return _react(mp, j, channels, radius, _matrix(mp, derivative, 3 + j))


def _derivative(mp, response, e):
    if not mp.isfinite(e) or not 0 <= e <= mp.mpf(shifted.LIMIT):
        raise ValueError("energy outside the archived response window")
    z = (e - mp.mpf(shifted.ENERGY)) / mp.mpf(shifted.STEP)
    n = 3 + response.J
    g = mp.zeros(n)
    for coeff in reversed(response.coefficients):
        g = g * z + _matrix(mp, coeff, n)
    d = mp.inverse(g)
    return (d + d.T) / 2


def derivative(response, energy, digits=50):
    """Evaluate a shifted.Response in a local arbitrary-precision context."""
    mp = _context(digits)
    return _derivative(mp, response, mp.mpf(energy))


def _compare(mp, k, t, reference, moved):
    """Normalize the outgoing flux to the same entrance surface value."""
    ref, beta, _ = reference
    slope, currents, _ = moved
    if not all(v > 0 for v in beta):
        raise ArithmeticError("a relative current test requires nonzero reference flux")
    # Apply the inverse unit-determinant transfer to [1, kappa*slope].
    norm = t[1, 1] - t[0, 1] * k * slope
    mapped = (t[0, 0] * k * slope - t[1, 0]) / (k * norm)
    change = max(abs(u / (abs(norm) ** 2 * v) - 1) for u, v in zip(currents, beta, strict=True))
    return dict(
        max_current_change=float(change),
        entrance_change=float(abs(mapped / ref - 1)),
        loss_residual=float(abs(1 + slope.imag / mp.fsum(currents))),
    )


def check(response, energy, radii=(44, 48, 52), digits=50):
    """Test exterior-surface invariance of a fixed shifted.Response.

    Invert the archived response series at one energy without binary64
    intermediate evaluation. For every surface solve outgoing matching anew,
    then normalize to unit entrance amplitude at the original surface.
    """
    mp = _context(digits)
    j, e = response.J, mp.mpf(energy)
    channels = _channels(mp, j, response.release, e)
    start = _radius(mp, response.radius)
    d = _derivative(mp, response, e)
    reference = _react(mp, j, channels, start, d)
    rows = []
    for radius in radii:
        stop = _radius(mp, radius)
        result, t, error, asym = _transport(mp, j, channels, start, stop, d)
        final = _react(mp, j, channels, stop, result)
        rows.append(
            dict(
                J=j,
                energy_ev=float(e * 10**6),
                start_fm=float(start),
                stop_fm=float(stop),
                digits=digits,
                **_compare(mp, channels[0][1], t, reference, final),
                wronskian_error=float(error),
                derivative_asymmetry=float(asym),
            )
        )
    return rows


def _step_series(channel, r, h, u, p):
    """Advance both fundamental columns with a Taylor series in energy.

    Consecutive pairs store the two independent columns at each energy
    order. Only the order immediately below contributes to the source.
    """
    ell, kappa, b, k2, dk2 = channel
    v = h / r
    w = v * v
    mass, delta = k2 * h * h, -dk2 * h * h
    q = b * h * v
    c0, c1, c2 = ell * (ell + 1) * w + q - mass, v * (q - 2 * mass), -w * mass
    am2 = am1 = [Decimal(0)] * len(u)
    a0, a1 = u, [h * x / kappa for x in p]
    value = [x + y for x, y in zip(a0, a1, strict=True)]
    slope = a1.copy()
    digits = getcontext().prec
    tiny = Decimal(10) ** (5 - digits) * min(1, abs(h / kappa))
    small = 0
    for n in range(3 * digits + len(u) + 24):
        alpha = -2 * v * n * (n + 1)
        beta = c0 - w * n * (n - 1)
        scale = Decimal(1) / ((n + 1) * (n + 2))
        source = [Decimal(0), Decimal(0)]
        a2 = []
        for i in range(len(u)):
            x = alpha * a1[i] + beta * a0[i] + c1 * am1[i] + c2 * am2[i]
            y = (x + source[i]) * scale
            a2.append(y)
            value[i] += y
            slope[i] += (n + 2) * y
            source.append(delta * (a0[i] + 2 * v * am1[i] + w * am2[i]))
        small = small + 1 if (n + 2) * max(map(abs, a2)) < tiny else 0
        if small >= 6 and n >= len(u):
            return value, [kappa * x / h for x in slope]
        am2, am1, a0, a1 = am1, a0, a1, a2
    raise ArithmeticError("energy-dependent radial transfer did not converge")


@lru_cache(maxsize=128)
def _series(ell, ch, release, start, stop, size, digits):
    # Decimal arithmetic accelerates the real power series. The energy,
    # scale and constants must represent the same binary inputs as check().
    with localcontext(Context(prec=int(digits) + _GUARD)):
        kappa = Decimal(float(fb.KAPPA[ch]))
        b = Decimal(float(fb.CHARGE[ch])) / kappa
        k2 = (Decimal(shifted.ENERGY) + release) / kappa
        channel = ell, kappa, b, k2, Decimal(shifted.STEP) / kappa
        r = start
        u = [Decimal(0)] * (2 * size)
        p = u.copy()
        u[0] = p[1] = Decimal(1)
        limit = 2 / k2.sqrt()
        for _ in range(10000):
            if r == stop:
                return tuple(tuple(map(str, a[i::2])) for a in (u, p) for i in (0, 1))
            bound = min(r / 4, limit)
            new = stop if abs(stop - r) <= bound else r + bound.copy_sign(stop - r)
            u, p = _step_series(channel, r, new - r, u, p)
            r = new
    raise ArithmeticError("energy transfer exceeded step budget")


def _expanded(mp, response, stop, digits, product_start=None):
    j = response.J
    n = 3 + j
    size = len(response.coefficients)
    _channels(mp, j, response.release, shifted.ENERGY)
    start = _radius(mp, response.radius)
    end = _radius(mp, stop)

    def dec(x):
        return Decimal(mp.nstr(mp.mpf(x), mp.dps + 3))

    transfer = []
    for ch, release in enumerate([0, *response.release]):
        initial = _radius(mp, product_start) if ch and product_start is not None else start
        entries = _series(
            int(j) if ch else 0, ch, dec(release), dec(initial), dec(end), size, digits
        )
        transfer.append([[mp.mpf(x) for x in row] for row in entries])
    channels = transfer[:1] + _products(j, transfer)
    g = [_matrix(mp, v, n) for v in response.coefficients]

    def product(k, offset):
        # Coefficient of A G+B or C G+D. A,B,C,D are diagonal.
        result = mp.zeros(n)
        for i, matrices in enumerate(channels):
            row = matrices[offset]
            for col in range(n):
                result[i, col] = mp.fsum(row[m] * g[k - m][i, col] for m in range(k + 1))
            result[i, i] += matrices[offset + 1][k]
        return result

    # Solve G_new (C G+D) = A G+B order by order on the right.
    den, series = [], []
    for k in range(size):
        den.append(product(k, 2))
        if not k:
            inverse = mp.inverse(den[0])
        rhs = product(k, 0)
        for m in range(k):
            rhs -= series[m] * den[k - m]
        term = rhs * inverse
        if mp.mnorm(term - term.T, mp.inf) > mp.mpf(10) ** (-digits) * max(
            1, mp.mnorm(term, mp.inf)
        ):
            raise ArithmeticError("transported Green function lost symmetry")
        series.append((term + term.T) / 2)
    return series


def relocate(response, stop=40.0, digits=50, *, product_start=None):
    """Transport all Green-function Taylor coefficients, then round for archival."""
    mp = _context(digits)
    series = _expanded(mp, response, stop, digits, product_start)
    return shifted.Response(
        response.J,
        float(stop),
        np.asarray(response.release, dtype=float),
        np.array([term.tolist() for term in series], dtype=float),
    )


def relocation_check(response, moved, energies=(0.0, shifted.ENERGY, shifted.LIMIT), digits=50):
    """Compare the transported, rounded series to pointwise Coulomb matching."""
    mp = _context(digits)
    j = response.J
    if moved.J != j or not np.array_equal(moved.release, response.release):
        raise ValueError("inconsistent surface channels")
    start = _radius(mp, response.radius)
    stop = _radius(mp, moved.radius)
    rows = []
    for value in energies:
        e = mp.mpf(value)
        channels = _channels(mp, j, response.release, e)
        reference = _react(mp, j, channels, start, _derivative(mp, response, e))
        final = _react(mp, j, channels, stop, _derivative(mp, moved, e))
        t = _transfer(mp, channels[0], start, stop)
        rows.append(
            dict(
                J=j,
                energy_ev=float(e * 10**6),
                start_fm=float(start),
                stop_fm=float(stop),
                digits=digits,
                **_compare(mp, channels[0][1], t, reference, final),
            )
        )
    return rows
