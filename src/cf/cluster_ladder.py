"""Nested S and D cluster grids and precision-refined intrinsic spectra."""

import mpmath
import numpy as np
from scipy.linalg import eigh

from . import continuum, coupled_nn, intrinsic, intrinsic_extension, precision, solid, spinors
from . import pionless as nn
from . import tensor_basis as tb
from .tensor_basis import Basis

EXTRA_D = intrinsic_extension.EXTRA_D + (1.15, 15.4, 0.31)
EXTRA_T = intrinsic_extension.EXTRA_T + (
    (1.45, 0.47),
    (3.60, 5.30),
    (0.47, 3.60),
    (2.30, 1.38),
    (0.70, 6.20),
    (4.40, 0.90),
)


def _check(k):
    if not isinstance(k, (int, np.integer)) or not 0 <= k <= len(EXTRA_T):
        raise ValueError(f"expected cluster grid 0 through {len(EXTRA_T)}")


def _trimer_basis(k, charge):
    size = min(k, len(intrinsic_extension.EXTRA_T))
    columns = [intrinsic_extension._trimer_basis(size, charge)]
    for b, c in EXTRA_T[size:k]:
        columns.append(intrinsic._trimer_basis(1, charge, ([b], [c])))

    def stack(parts):
        return Basis(
            np.concatenate([v.a for v in parts]),
            np.concatenate([v.labels for v in parts]),
            np.concatenate([v.axis for v in parts]),
            None,
            parts[0].spin,
        )

    return tuple(stack(parts) for parts in zip(*columns, strict=True))


def shapes(k):
    """Primitive geometry for staging integrals, with unsolved states marked by NaNs."""
    _check(k)
    b = np.array(intrinsic.COMPACT_D[7] + EXTRA_D[:k])

    def block():
        return intrinsic.Component(
            (1 / b**2)[:, None, None],
            np.zeros(len(b), np.int32),
            np.ones((len(b), 1)),
            np.empty(len(b)),
        )

    def empty(s, d):
        s.coeff.fill(np.nan)
        d.coeff.fill(np.nan)
        return intrinsic.State(np.nan, s, d, np.nan, len(s.coeff) + len(d.coeff), np.nan)

    states = [empty(block(), block())]
    for charge in (0, 1):
        s, d = _trimer_basis(k, charge)
        states.append(empty(intrinsic._component(s, charge, 0), intrinsic._component(d, charge, 2)))
    return tuple(states)


def _trimer(fit, charge, s, d, jobs):
    # Embed the trimer at J=0 beside a noninteracting spin-1/2 spectator.
    # Keep the six permutations of particles 0..2 with weight 1/6.

    keys = (
        ("three", 2 * charge, 0, 0),
        ("three", 2 * charge + 1, 0, 0),
        ("three", 2 * charge + 1, 2, 0),
    )
    w, active = spinors._coefficients(0, keys, False)
    w = w * 4
    active = active.copy()
    active[..., [i for i, p in enumerate(solid.PERMS) if p[3] != 3]] = 0
    # Bit 0 selects norm and kinetic terms. Bit 13 selects triple (0,1,2).
    # Disable every central, tensor and Coulomb term involving the spectator.
    mask = 1 | (1 << 13)
    for i, (_, b) in enumerate(tb.PAIRS):
        if b < 3:
            mask |= (1 << (1 + i)) | (1 << (7 + i))
    active &= mask
    a = np.concatenate([s.a, d.a])
    count = len(a)
    labels = np.r_[s.labels - 2 * charge, np.full(len(d.labels), 2, np.int32)]
    order = (labels == 2).astype(np.int32)
    axes = np.zeros((count, 2, 3))
    axes[len(s.a) :, 0, :] = d.axis
    scale = (8 * np.linalg.det(a)) ** 0.75
    scale[len(s.a) :] /= np.einsum("ni,nij,nj->n", d.axis, np.linalg.inv(d.a), d.axis) / 2
    t = nn.permutations_and_weights(4)[0].copy()
    t[:, 2, :] = t[:, :, 2] = [0, 0, 1]
    t[0] = np.eye(3)
    raw = np.empty((count, 24, 15))
    raw[:, :, :9] = (t.transpose(0, 2, 1) @ a[:, None] @ t).reshape(count, 24, 9)
    raw[:, :, 9:] = (axes[:, None] @ t).reshape(count, 24, 6)
    params = np.array([*nn.INTERACTION, fit.strength, fit.cutoff**2 / 2])
    params[3] = fit.central
    params[4] = intrinsic.THREE_BODY
    params[6] = fit.central_cutoff**2 / 2
    arr = np.zeros((count, count, 4))
    tb._parallel(
        jobs,
        spinors._kernel("paired").wick,
        count,
        len(keys),
        0,
        0,
        raw,
        labels,
        order,
        params,
        tb.DIFF,
        spinors._shifts(),
        solid.edges(),
        w,
        active,
        arr,
    )

    def full(i):
        values = _product(
            (arr[:, :, i], arr[:, :, i + 2]), _product((scale[:, None], 0.0), (scale[None, :], 0.0))
        )
        return tuple(x + np.tril(x, -1).T for x in values)

    n = full(0)
    # The only spectator contribution is kinetic energy 3 KIN / 4.
    h = _sum(full(1), _product(n, _product((-0.75, 0.0), (nn.KIN, 0.0))))
    return n, h


def _sum(a, b):
    return precision._add(*precision._add(*a, b[0]), b[1])


def _product(a, b):
    """Elementwise multiplication, using Dekker's split for the leading product."""

    def split(x):
        t = 134217729.0 * x
        p = t - (t - x)
        return p, x - p

    x, dx = a
    y, dy = b
    v = x * y
    p, q = split(x)
    r, s = split(y)
    err = (((p * r - v) + q * r) + p * s) + q * s
    return precision._add(v, err, x * dy + dx * y)


def _matmul(a, b, jobs):
    """Accumulate (A+dA) (B+dB) directly with the native residual kernel."""
    rhs = np.zeros((len(a[0]), b[0].shape[1]))
    inputs = tuple(np.ascontiguousarray(v) for v in (-a[0], a[1], *b))
    return precision._residual(inputs[0], inputs[1], 1.0, *inputs[2:], rhs, jobs)[:2]


def _deuteron(fit, widths):
    """Analytic radial S and D matrix elements in 50 decimal digits."""
    mp = mpmath.mp.clone()
    mp.dps = 50
    a = [mp.mpf(float(w)) for w in widths]
    m = len(a)
    norm, ham = np.zeros((2, 2, 2 * m, 2 * m))

    def moment(power, decay):
        p = mp.mpf(power + 1) / 2
        return mp.gamma(p) / (2 * decay**p)

    coeff = [moment(2 * ell + 2, z / 2) ** (-mp.mpf("0.5")) for ell in (0, 2) for z in a]
    cutoff = mp.mpf(float(fit.cutoff)) ** 2 / 4
    central = mp.mpf(float(fit.central_cutoff)) ** 2 / 4
    kin = mp.mpf(float(coupled_nn.KINETIC))
    strength = mp.mpf(float(fit.strength))
    for i in range(2 * m):
        u = a[i % m]
        ell = 2 * (i // m)
        for j in range(i + 1):
            v = a[j % m]
            other = 2 * (j // m)
            decay = (u + v) / 4
            scale = coeff[i] * coeff[j]
            power = ell + other + 2
            n = h = mp.zero
            if ell == other:
                n = scale * moment(power, decay)
                h = kin * (ell + 1.5) * u * v / (u + v) * n
                h += float(fit.central) * scale * moment(power, decay + central)
            if ell:
                angular = -2 if other else mp.sqrt(8)
                h += angular * strength * scale * moment(power + 2, decay + cutoff)
            for mat, val in ((norm, n), (ham, h)):
                high = float(val)
                mat[:, i, j] = mat[:, j, i] = (high, float(val - high))
    return tuple(norm), tuple(ham)


def _solve(state, n, h, jobs, *, corrections=None):
    """Improve the complete generalized eigenbasis by two-word Rayleigh corrections."""
    metric = np.linalg.eigvalsh(n[0])
    if not (metric[0] > intrinsic.TOL * metric[-1]):
        raise ArithmeticError("cluster overlap lost an independent direction")
    _, c = eigh(h[0], n[0])
    c = np.ascontiguousarray(c)
    probe = n[0] @ c
    peaks = np.argmax(abs(probe), axis=0)
    peaks[0] = np.argmax(abs(probe[: len(state.s.coeff), 0]))
    c *= np.sign(probe[peaks, np.arange(len(c))])
    ident = np.eye(len(c))

    def project(a, c):
        return _matmul(tuple(x.T for x in c), _matmul(a, c, jobs), jobs)

    def estimates(c):
        gram = project(n, c)
        ray = project(h, c)
        # The diagonal Rayleigh quotient is close to a simple eigenvalue.
        gd = tuple(g.diagonal() for g in gram)
        hd = tuple(v.diagonal() for v in ray)
        w = hd[0] / gd[0]
        delta = _sum(hd, _product(gd, (-w, 0.0)))[0] / gd[0]
        values = precision._add(w, 0.0, delta)
        residual = _sum(ray, _product(gram, (-values[0], -values[1])))
        return gram, values, residual[0]

    pair = (c, np.zeros_like(c))
    for _ in range(2):
        gram, values, res = estimates(pair)
        w = values[0]
        gaps = w[None, :] - w[:, None]
        np.fill_diagonal(gaps, 1.0)
        if np.min(np.diff(w)) < 1e-10:
            raise ArithmeticError("unresolved cluster eigenvalue gap")
        q = res / gaps
        np.fill_diagonal(q, -0.5 * ((gram[0].diagonal() - 1.0) + gram[1].diagonal()))
        pair = _sum(pair, _matmul(pair, (q, np.zeros_like(q)), jobs))

    # Report conditioning of the binary64 export separately from the two-word check.
    c = pair[0]
    gram, values, res = estimates((c, np.zeros_like(c)))
    error = float(np.max(abs(gram[0] - ident + gram[1])))
    w = values[0]
    residual = np.linalg.norm(res + gram[0] * values[1], axis=0)
    if not (error < 1e-8 and max(residual) < 1e-6):
        raise ArithmeticError("inaccurate refined cluster eigensystem")
    if corrections is not None:
        full_gram, full_values, full_res = estimates(pair)
        orth = np.max(abs(full_gram[0] - ident + full_gram[1]))
        if not (orth < 1e-20 and np.max(abs(full_res)) < 1e-16):
            raise ArithmeticError("two-word refinement did not converge")
        corrections.append((_sum(full_values, (-w, 0.0))[0], pair[1]))
    state.energy = float(w[0])
    state.residual = float(residual[0])
    split = len(state.s.coeff)
    state.s.coeff = c[:split, 0].copy()
    state.d.coeff = c[split:, 0].copy()
    d = c[:, 0:1].copy()
    d[:split] = 0.0
    state.d_probability = float(project(n, (d, np.zeros_like(d)))[0][0, 0])
    return continuum.Spectrum(w, c, error, float(np.max(residual)))


def extended(k, jobs=1):
    """Return the ordinary triple and a list of (energy, coefficient) low words."""
    if not isinstance(jobs, (int, np.integer)) or jobs < 1:
        raise ValueError("expected a positive job count")
    states = shapes(k)
    fit = coupled_nn.calibrate()
    d = states[0]
    low = []
    spec = [_solve(d, *_deuteron(fit, d.s.widths[:, 0, 0]), jobs, corrections=low)]
    for charge, st in enumerate(states[1:]):
        matrices = _trimer(fit, charge, *_trimer_basis(k, charge), jobs)
        spec.append(_solve(st, *matrices, jobs, corrections=low))
    return (fit, states, tuple(spec)), low


def ladder(k, jobs=1):
    """Retain every S,D state of the selected intrinsic grids."""
    return extended(k, jobs)[0]
