"""High-precision scalar reference for weak four-body kinetic integrals.

Let X contain three Jacobi vectors, A and B the Gaussian precisions and
C = (A+B)^-1. Work in the common coordinate frame *after* permuting the ket.
The two ball constraints apply to the volume of integration. Gradients act
on the Gaussian functions inside that volume, never on step functions.

For the normalized Gaussian let P be the allowed probability and S the
integral of X X^T over the allowed domain. For each standardized cut axis
u (u^T C u = 1), let Y = X^T u. Gaussian integration by parts gives

    S = 3 P C - sum_u (C u) h_u^T,
    h_u = E[X (Y/|Y|) delta(|Y|-s) 1[other cut]].

The surface vectors are analytic conditional normal moments. Only P needs
one-dimensional quadrature. This provides a check independent of the angular
expansion and the two-radius series in restricted_overlap.
"""

from .restricted_overlap import _context, _cut, _matrix


def _density(mp, x):
    return mp.sqrt(2 / mp.pi) * x**2 * mp.exp(-(x**2) / 2)


def _maxwell(mp, x):
    return mp.gammainc(mp.mpf("1.5"), 0, x**2 / 2, regularized=True)


def _ball(mp, radius, mean, sigma):
    """Probability for a shifted isotropic normal inside a ball in 3D."""
    if not mean:
        return _maxwell(mp, radius / sigma)
    a = (radius - mean) / sigma
    b = (radius + mean) / sigma
    t = radius * mean / sigma**2
    gap = mp.exp(-(a**2) / 2) * mp.expm1(-2 * t)
    return (mp.erf(a / mp.sqrt(2)) + mp.erf(b / mp.sqrt(2))) / 2 + sigma * gap / (
        mp.sqrt(2 * mp.pi) * mean
    )


def _slope(mp, radius, mean, sigma):
    """Derivative of the ball probability along the mean displacement."""
    # The divergence theorem reduces this to the surface integral of
    # cos(theta) times the displaced Gaussian. Keep exp(±t) scaled.
    t = radius * mean / sigma**2
    if t < 1:
        angular = t * mp.hyp0f1(mp.mpf("2.5"), t**2 / 4) / 3
        angular *= mp.exp(-(radius**2 + mean**2) / (2 * sigma**2))
    else:
        down = mp.exp(-(((radius - mean) / sigma) ** 2) / 2)
        up = mp.exp(-(((radius + mean) / sigma) ** 2) / 2)
        angular = ((t - 1) * down + (t + 1) * up) / (2 * t**2)
    return -mp.sqrt(2 / mp.pi) * radius**2 * angular / sigma**3


def _moments(mp, cov, limits):
    if not limits:
        return mp.one, 3 * cov
    x, u = limits[0]
    a = cov * u
    if len(limits) == 2:
        y, v = limits[1]
        b = cov * v
        rho = (u.T * b)[0]
        # Flip the second cut axis so the conditional shift is nonnegative.
        if rho < 0:
            rho, v, b = -rho, -v, -b
        residual = v - rho * u
        sigma = mp.sqrt((residual.T * cov * residual)[0])
    if len(limits) == 1 or sigma < mp.eps * 10**8:
        # A shared face contributes once. The tighter standardized cut wins.
        p = _maxwell(mp, x)
        return p, 3 * p * cov - x * _density(mp, x) * a * a.T

    if not rho:
        p = _maxwell(mp, x) * _maxwell(mp, y)
    else:
        # x <= y. Resolve a thin conditional transition just below x when
        # the two axes are nearly parallel and the radii almost agree.
        width = mp.sqrt(6 * mp.dps)
        end = min(x, width)
        split = (y - width * sigma) / rho
        points = [0, *sorted({t for t in (1, split) if 0 < t < end}), end]
        p = mp.quad(lambda r: _density(mp, r) * _ball(mp, y, rho * r, sigma), points)

    def surface(s, t, left, right):
        mean = rho * s
        prob = _ball(mp, t, mean, sigma)
        slope = _slope(mp, t, mean, sigma)
        return _density(mp, s) * (left * s * prob + (right - rho * left) * slope)

    s = 3 * p * cov - a * surface(x, y, a, b).T - b * surface(y, x, b, a).T
    return p, (s + s.T) / 2


def scalar_forms(a, b, bra=None, ket=None, *, digits=50):
    """Return raw scalar overlap and interior gradient product.

    Inputs a and b are real positive-definite 3 by 3 precision matrices in
    the same mass-scaled Jacobi coordinates. Each optional cut is a pair
    (axis, radius). Apply any ket rotation to *both* b and its axis first.

    The volume convention is det(a+b)^(-3/2) without cuts. The kinetic
    result excludes the common ℏ²/(2m), spin factors and any radial Bloch
    term. For direct reduced radial matching with u=r R, add u(s)v(s)/s
    to the spatial radial gradient integral before multiplying by κ.
    """
    mp = _context(digits)
    a, b = _matrix(mp, a), _matrix(mp, b)
    cov = mp.inverse(a + b)
    limits = []
    for side in (bra, ket):
        if side is not None:
            axis, radius = _cut(mp, side)
            scale = mp.sqrt((axis.T * cov * axis)[0])
            limits.append((radius / scale, axis / scale))
    limits.sort(key=lambda x: x[0])
    if limits and not limits[0][0]:
        return mp.zero, mp.zero
    p, second = _moments(mp, cov, limits)
    volume = mp.det(a + b) ** mp.mpf("-1.5")
    gradient = a * second * b
    return volume * p, volume * mp.fsum(gradient[i, i] for i in range(3))


def quadratic_forms(a, b, left, right, bra=None, ket=None, *, digits=32):
    """Check the Wick graph for one solid H₂ harmonic on each Gaussian.

    The scalar contraction on Y=Xᵀp and Z=Xᵀq is
    ((Y·Z)²−Y² Z²/3)/10. Its uncut average is (pᵀ C q)². Insert each
    dot product by perturbing the *precision*, keeping both physical cuts
    fixed. For the gradient product the exponential and single-polynomial
    terms come from moving M,p,q along −(AB+BA),−Bp,−Aq respectively.
    The two-polynomial term is 2(p·q)(Y·Z)/3 by differentiation.

    This slow check uses up to three nested central differences of the
    restricted scalar integral. Guard digits allow for division by h³.
    Intended for moderately conditioned test geometries.
    """
    from .restricted_overlap import _term

    mp = _context(digits)
    places = (digits + 1) // 2 + 4
    mp.dps += 3 * places
    a, b = _matrix(mp, a), _matrix(mp, b)
    p, q = (_cut(mp, (v, 1))[0] for v in (left, right))
    bra, ket = _cut(mp, bra), _cut(mp, ket)
    identity = mp.eye(3)
    zero = mp.zeros(3)
    h = mp.mpf(10) ** -places
    m = a + b

    def integral(precision):
        return _term(mp, precision, zero, bra, ket, identity)

    def bilinear(p, q):
        return p * q.T + q * p.T

    def angular(m, p, q):
        cross = h * bilinear(p, q)
        pp, qq = h * bilinear(p, p), h * bilinear(q, q)
        dot2 = integral(m + cross) + integral(m - cross) - 2 * integral(m)
        radii = (
            integral(m + pp + qq)
            + integral(m - pp - qq)
            - integral(m + pp - qq)
            - integral(m - pp + qq)
        ) / 4
        return (dot2 - radii / 3) / (10 * h**2)

    def moved(t):
        return angular(m - t * (a * b + b * a), p - t * (b * p), q - t * (a * q))

    cross = h * bilinear(p, q)
    dot = (integral(m - cross) - integral(m + cross)) / (2 * h)
    gradient = (moved(h) - moved(-h)) / (2 * h) + 2 * (p.T * q)[0] * dot / 3
    return angular(m, p, q), gradient
