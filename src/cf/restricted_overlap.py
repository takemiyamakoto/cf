"""Finite-radius reference for scalar four-body Gaussian overlaps.

For one Cartesian component let M=A+T^t B T, with T the ket permutation.
The unrestricted integral is det(M)^(-3/2) in the convention of solid.cpp.
Under its normalized Gaussian measure two relative coordinates u^t X and
v^t X have covariance entries u^t M^-1 v, independently in each component.
Hence the restriction is the joint probability for two correlated Maxwell
radii. The permutation acts on the ket's cut axis as well as its exponent.

This is an independent check on overlap kernels. A kinetic operator also
requires boundary terms, and non-scalar waves require angular moments.
"""

import mpmath
import numpy as np

from . import solid


def _context(digits):
    if not isinstance(digits, int) or digits < 20:
        raise ValueError("expected at least 20 decimal digits")
    mp = mpmath.mp.clone()
    mp.dps = digits + 18
    return mp


def _matrix(mp, a):
    a = mp.matrix(a.tolist() if isinstance(a, np.ndarray) else a)
    if a.rows != 3 or a.cols != 3 or any(not mp.isfinite(x) or x.imag for x in a):
        raise ValueError("expected a real 3 by 3 Gaussian precision")
    # Matrix products forming the Jacobi rotation can be asymmetric by an ulp.
    if mp.mnorm(a - a.T, mp.inf) > mp.mpf("1e-13") * mp.mnorm(a, mp.inf):
        raise ValueError("asymmetric Gaussian precision")
    a = (a + a.T) / 2
    mp.cholesky(a)
    return a


def _rotation(mp, permutation):
    if tuple(sorted(permutation)) != (0, 1, 2, 3):
        raise ValueError("invalid four-particle permutation")
    if tuple(permutation) == (0, 1, 2, 3):
        return mp.eye(3)
    # Same mass-scaled Jacobi convention as pionless.state_weights.
    t = mp.matrix([[1, -1, 0, 0], [1, 1, -2, 0], [1, 1, 1, -3]])
    for i, n in enumerate((2, 6, 12)):
        for j in range(4):
            t[i, j] /= mp.sqrt(n)
    return mp.matrix([[t[i, j] for j in permutation] for i in range(3)]) * t.T


def _cut(mp, pair):
    if pair is None:
        return None
    vector, radius = pair
    axis = mp.matrix(vector.tolist() if isinstance(vector, np.ndarray) else vector)
    r = mp.mpf(radius)
    if (
        axis.rows != 3
        or axis.cols != 1
        or not mp.norm(axis)
        or any(not mp.isfinite(x) or x.imag for x in axis)
        or not mp.isfinite(r)
        or r < 0
    ):
        raise ValueError("expected a nonzero three-axis and nonnegative finite radius")
    return axis, r


def _single(mp, x):
    return mp.gammainc(mp.mpf("1.5"), 0, x * x / 2, regularized=True)


def _joint(mp, x, y, rho, complementary):
    """Joint lower probability for standardized radii and |correlation|."""
    x, y = sorted((x, y))
    if x == 0:
        return mp.zero
    if complementary < mp.eps * 10**8:
        return _single(mp, x)
    if rho == 0:
        return _single(mp, x) * _single(mp, y)
    if rho > mp.mpf("0.96"):
        # Given a standard first radius t, the other radius has a noncentral
        # chi distribution with three degrees of freedom. Resolve the thin
        # transition layer as the two cuts approach perfect correlation.
        s = complementary
        h = s * mp.sqrt(2)

        def density(t):
            if not t:
                return mp.zero
            d = rho * t
            lo, hi = (y - d) / h, (y + d) / h
            p = (mp.erf(hi) + mp.erf(lo)) / 2
            p += s * (mp.exp(-hi * hi) - mp.exp(-lo * lo)) / (d * mp.sqrt(2 * mp.pi))
            return mp.sqrt(2 / mp.pi) * t * t * mp.exp(-t * t / 2) * p

        end = min(x, mp.sqrt(6 * mp.dps))
        width = mp.sqrt(6 * mp.dps) * s
        points = [mp.zero, *sorted({t for t in (mp.one, (y - width) / rho) if 0 < t < end}), end]
        return mp.quad(density, points)
    # Expand sinh(z)/z from the angular integral. With b=1-rho^2 the
    # weights b^(3/2) (3/2)_k rho^(2k)/k! sum to one. Each term multiplies
    # two regularized lower gamma functions of order 3/2+k.
    q = rho * rho
    b = 1 - q
    a = mp.mpf("1.5")
    u, v = x * x / (2 * b), y * y / (2 * b)
    p = mp.gammainc(a, 0, u, regularized=True)
    r = mp.gammainc(a, 0, v, regularized=True)
    weight = b * mp.sqrt(b)
    total = weight * p * r
    du = u**a * mp.exp(-u) / mp.gamma(a + 1)
    dv = v**a * mp.exp(-v) / mp.gamma(a + 1)
    for k in range(1, 50 * mp.dps):
        ratio = q * (a / k)
        weight *= ratio
        p -= du
        r -= dv
        # P(a,t) decreases with a. Loss of the last absolute digits in
        # either downward probability update is below the guard precision.
        if min(p, r) <= 0:
            return total
        term = weight * p * r
        total += term
        if ratio < 1 and term <= total * (1 - ratio) * mp.eps * 10**8:
            return total
        a += 1
        du *= u / a
        dv *= v / a
    raise ArithmeticError("two-radius overlap series did not converge")


def _term(mp, a, b, bra, ket, rotation):
    m = a + rotation.T * b * rotation
    det = mp.det(m)
    norm = 1 / (det * mp.sqrt(det))
    if ket is None and bra is None:
        return norm
    c = m**-1
    if ket is not None:
        ket = (rotation.T * ket[0], ket[1])
    cuts = [pair for pair in (bra, ket) if pair is not None]
    scales = [mp.sqrt((axis.T * c * axis)[0]) for axis, _ in cuts]
    radii = [r / d for (_, r), d in zip(cuts, scales, strict=True)]
    if len(radii) == 1:
        return norm * _single(mp, radii[0])
    rho = abs((bra[0].T * c * ket[0])[0]) / (scales[0] * scales[1])
    if rho > 1 + mp.eps * 10**8:
        raise ArithmeticError("invalid correlation")
    # The Gram determinant identity gives sqrt(1-rho²) without subtracting
    # nearly equal numbers. Permutations within a partition can map one
    # radius onto itself, even at coincident limits.
    u, v = bra[0], ket[0]
    cross = mp.matrix([u[i] * v[j] - u[j] * v[i] for i, j in ((1, 2), (2, 0), (0, 1))])
    complementary = mp.sqrt((cross.T * m * cross)[0] / det) / (scales[0] * scales[1])
    return norm * _joint(mp, *radii, min(rho, mp.one), complementary)


def scalar_overlap(a, b, *, bra=None, ket=None, permutation=(0, 1, 2, 3), digits=50):
    """Return a raw spatial overlap with up to two (Jacobi axis, radius) cuts.

    A cut requires the length of the three-vector sum_i axis_i X_i to be
    smaller than radius, in fm. Both cuts are specified before permutation.
    Neither normalization factors nor spin/isospin weights are included.
    """
    mp = _context(digits)
    return _term(
        mp, _matrix(mp, a), _matrix(mp, b), _cut(mp, bra), _cut(mp, ket), _rotation(mp, permutation)
    )


def channel_blocks(left, right, bra_radius, ket_radius, *, j=0, digits=50):
    """Return direct and exchange overlaps of two scalar channel primitives.

    A direct term preserves the same partition, including a possible swap
    of the two deuterons. All rearrangements count as exchange here.

    A None radius leaves that side unrestricted. The return value uses the
    same unnormalized convention as spinors.elements. Use the coefficient
    and Gaussian scale separately when contracting with cluster eigenvectors.
    """
    if j not in (0, 2):
        raise ValueError("expected J=0 or 2")
    mp = _context(digits)

    def unpack(row, radius):
        matrix, key, axes = row[:3]
        if len(axes) or key[0] not in ("dd", "three") or (j == 2 and key[0] == "three"):
            raise ValueError("expected scalar channel rows")
        spin, iso = solid.wave(j, key)
        if len(spin) != 1:
            raise ValueError("expected scalar channel rows")
        # D-D is the distance between the two pair centers. In the 3+1
        # partition the third mass-scaled coordinate is sqrt(3/4) R.
        axis = (
            [0, mp.sqrt(mp.mpf(2) / 3), 1 / mp.sqrt(3)]
            if key[0] == "dd"
            else [0, 0, 2 / mp.sqrt(3)]
        )
        cut = _cut(mp, (axis, radius)) if radius is not None else None
        return _matrix(mp, matrix), cut, spin[0], iso

    a, bra, u, x = unpack(left, bra_radius)
    b, ket, v, y = unpack(right, ket_radius)
    direct, exchange = [], []
    for p, order, sign in zip(solid.PERMS, solid.ORDER, solid.SIGN, strict=True):
        weight = float(sign * (u @ v[order]) * (x @ y[order]))
        if abs(weight) > 1.0e-13:
            kind = left[1][0]
            same = kind == right[1][0] and (
                set(p[:2]) in ({0, 1}, {2, 3}) if kind == "dd" else p[3] == 3
            )
            bucket = direct if same else exchange
            bucket.append(mp.mpf(weight) * _term(mp, a, b, bra, ket, _rotation(mp, p)))
    return mp.fsum(direct) / 24, mp.fsum(exchange) / 24


def channel_overlap(left, right, bra_radius, ket_radius, *, j=0, digits=50):
    """Return the unnormalized antisymmetrized overlap of two scalar rows."""
    d, x = channel_blocks(left, right, bra_radius, ket_radius, j=j, digits=digits)
    return d + x


def examples():
    """Probe diffuse S waves in grid nine at two open lengths and two cuts."""
    from . import cluster_ladder, spinors

    states = cluster_ladder.shapes(9)
    for length in (12.0, 36.0):
        rows = [r for r in spinors.channel_rows(0, states, [1 / length**2]) if not r[2]]

        def largest(key):
            return min((r for r in rows if r[1] == key), key=lambda r: np.linalg.det(r[0]))

        d = largest(("dd", 0, 0))
        t = largest(("three", 1, 0, 0))
        for a, b in ((d, d), (d, t), (t, t)):
            prefactor = float((64 * np.linalg.det(a[0]) * np.linalg.det(b[0])) ** 0.75)
            df, xf = channel_blocks(a, b, None, None)
            for radius in (26, 32):
                dc, xc = channel_blocks(a, b, radius, radius)
                yield dict(
                    length_fm=length,
                    split_fm=radius,
                    bra=a[1][0],
                    ket=b[1][0],
                    full=float(prefactor * (df + xf)),
                    direct_only_cut=float(prefactor * (dc + xf)),
                    both_cut=float(prefactor * (dc + xc)),
                    exchange_removed=float(prefactor * (xf - xc)),
                )
