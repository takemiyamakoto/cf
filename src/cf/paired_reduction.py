"""Eliminate the energy-dependent closed channels before varying the join."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import lapack

from . import cluster_ladder as cl
from . import paired_basis, paired_math, precision, shifted


def subset(j, n, closed, compact, stored=paired_basis.COMPACT):
    m = (3 + j) * len(paired_basis.widths())
    offset = n - stored * (j + 2)
    size, r = divmod(offset - m, paired_basis.NINNER)
    if r or size <= 0 or not 1 <= closed <= paired_basis.NINNER or not 0 <= compact <= stored:
        raise ValueError("inconsistent block request")
    return np.r_[:m, offset : offset + compact * (j + 2), m : m + size * closed]


def _transpose(pair):
    return tuple(a.T for a in pair)


def _sym(a):
    return tuple(v * 0.5 for v in cl._sum(a, _transpose(a)))


def _minus(a, b):
    return cl._sum(a, (-b[0], -b[1]))


def _energy(state, low, energy):
    return cl._sum((2 * state.energy, 2 * low[0][0]), (energy, 0.0))


def factor(a, positive):
    if positive:
        tri, info = lapack.dpotrf(a, lower=1, clean=False)
        if info:
            raise ArithmeticError(f"nonpositive interior pivot {info}")

        def solve(b):
            x, info = lapack.dpotrs(tri, b, lower=1)
            precision._check(info)
            return x

        return solve
    h = a.copy(order="F")
    if hasattr(lapack, "dsytrs"):
        work, info = lapack.dsytrf_lwork(len(h), lower=1)
        precision._check(info)
        tri, piv, info = lapack.dsytrf(h, lower=1, lwork=int(work), overwrite_a=True)
        precision._check(info)

        def solve(b):
            x, info = lapack.dsytrs(tri, piv, b, lower=1)
            precision._check(info)
            return x
    else:
        tri, piv, info = lapack.dgetrf(h, overwrite_a=True)
        precision._check(info)

        def solve(b):
            x, info = lapack.dgetrs(tri, piv, b)
            precision._check(info)
            return x

    return solve


def schur(a, m, positive, jobs):
    """Stationary Schur identity. The last correction is quadratic in the residual."""
    solve = factor(a[0][m:, m:], positive)
    x = np.vstack((np.eye(m), -solve(a[0][m:, :m])))
    y = x, np.zeros_like(x)
    first = None
    for i in range(4):
        ax = paired_math.dot(a, y, jobs)
        r = tuple(p[m:] for p in ax)
        delta = solve(r[0])
        corr = cl._matmul(_transpose(r), (delta, np.zeros_like(delta)), jobs)
        estimate = _minus(cl._matmul(_transpose(y), ax, jobs), corr)
        if i == 0:
            first = np.linalg.norm(r[0]) / np.linalg.norm(a[0][m:, :m])
        relative = np.linalg.norm(delta) / np.linalg.norm(y[0][m:])
        y = cl._sum(y, (np.vstack([np.zeros((m, m)), -delta]), 0.0))
        if not np.isfinite(relative) or relative > 0.5:
            raise ArithmeticError("unstable closed-channel refinement")
        if relative < 2.0e-10:
            break
    if relative >= 2.0e-10:
        raise ArithmeticError(f"closed-channel corrections stalled at {relative}")
    diag = dict(
        initial_residual=first,
        last_relative_correction=relative,
        iterations=i + 1,
        max_form_correction=np.max(abs(corr[0])),
    )
    return _sym(estimate), y, solve, diag


@dataclass
class Reduced:
    j: int
    energies: np.ndarray
    energy_low: np.ndarray
    dimension: int
    forms: tuple
    coefficients: list
    checks: list


def eliminate(j, level, low, matrix, closed, compact, jobs, stored=paired_basis.COMPACT):
    ids = subset(j, len(matrix), closed, compact, stored)
    m = (3 + j) * len(paired_basis.widths())
    states = level[1]
    forms = []
    checks = []
    for name, energy in [("norm", None), ("positive", -35.0)]:
        print("eliminating", name, j, len(ids), flush=True)
        e = None if energy is None else _energy(states[0], low[0], energy)
        a = paired_math.pencil(matrix, ids, e, jobs)
        form, y, solve, diag = schur(a, m, True, jobs)
        checks.append(dict(form=name, **diag))
        forms.append(form)
        del solve, y, a
    terms, extra = moments(matrix, ids, m, _energy(states[0], low[0], shifted.ENERGY), jobs)
    checks.extend(extra)
    return Reduced(
        j,
        np.array([x.energy for x in states]),
        np.array([q[0][0] for q in low]),
        len(ids),
        tuple(forms),
        terms,
        checks,
    )


def moments(matrix, ids, m, energy, jobs):
    """Refine all three repeated inverse solves using residuals in two words."""
    a = paired_math.pencil(matrix, ids, energy, jobs)
    form, y, solve, diag = schur(a, m, False, jobs)
    extra = [dict(form="collision", **diag)]
    ai = tuple(np.ascontiguousarray(x[m:, m:]) for x in a)
    del a
    # A(E) = A(40 eV) - z * (60 eV) N. Expand the Schur complement
    # using the stationary columns Y and repeated interior inverse moments.
    n = paired_math.pencil(matrix, ids, None, jobs)
    b = cl._product(paired_math.dot(n, y, jobs), (-shifted.STEP, 0.0))
    terms = [form, _sym(cl._matmul(_transpose(y), b, jobs))]
    v = tuple(x[m:] for x in b)
    ni = tuple(np.ascontiguousarray(x[m:, m:]) for x in n)
    del n
    for order in range(1, 4):
        x = solve(v[0])
        xx = x, np.zeros_like(x)
        for i in range(4):
            residual = _minus(v, paired_math.dot(ai, xx, jobs))
            if not i:
                first = np.linalg.norm(residual[0]) / np.linalg.norm(v[0])
            dx = solve(residual[0])
            relative = np.linalg.norm(dx) / np.linalg.norm(xx[0])
            if not np.isfinite(relative) or relative > 0.5:
                raise ArithmeticError("unstable inverse moment")
            xx = cl._sum(xx, (dx, 0.0))
            if relative < 2e-10 and i >= 1:
                break
        if relative >= 2e-10:
            raise ArithmeticError(f"moment {order} corrections stalled at {relative}")
        extra.append(
            dict(
                form=f"inverse{order}",
                initial_residual=first,
                last_relative_correction=relative,
                iterations=i + 1,
                max_form_correction=None,
            )
        )
        print("inverse", order, extra[-1], flush=True)
        terms.append(_sym(tuple(-u for u in cl._matmul(_transpose(v), xx, jobs))))
        v = cl._product(paired_math.dot(ni, xx, jobs), (shifted.STEP, 0.0))
        terms.append(_sym(tuple(-u for u in cl._matmul(_transpose(xx), v, jobs))))
    return terms, extra
