"""Mixed-precision boundary solves using two-word residuals for H and N separately."""

import ctypes
import os
import subprocess
import tempfile
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import lapack


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "precision.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-pthread",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(binary))
    real = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.residual.argtypes = [ctypes.c_int] * 4 + [ctypes.c_double] + [real] * 8
    lib.residual.restype = ctypes.c_int
    return lib.residual


def _residual(h, n, energy, x, dx, rhs, jobs):
    """Two-word representation of rhs - (h - energy*n) @ (x + dx)."""
    rows, cols = h.shape
    m = rhs.shape[1]
    if n.shape != h.shape or x.shape != dx.shape or x.shape != (cols, m) or len(rhs) != rows:
        raise ValueError("inconsistent residual shapes")
    hi = np.empty_like(rhs, order="C")
    lo = np.empty_like(hi)
    norm = np.empty(rows)
    if _kernel()(rows, cols, m, min(jobs, rows), energy, h, n, x, dx, rhs, hi, lo, norm):
        raise RuntimeError("could not start residual workers")
    if not all(np.isfinite(a).all() for a in (hi, lo, norm)):
        raise ArithmeticError("nonfinite residual")
    return hi, lo, norm.max()


def _add(x, dx, correction):
    """TwoSum, accumulate the low part, then renormalize."""
    t = x + correction
    v = t - x
    e = ((x - (t - v)) + (correction - v)) + dx
    y = t + e
    w = y - t
    return y, (t - (y - w)) + (e - w)


def _inverse(hi, lo):
    """Invert the small two-word channel response with pivoted decimal elimination."""
    with localcontext() as context:
        context.prec = 50
        a = np.array(
            [
                [Decimal.from_float(u) + Decimal.from_float(v) for u, v in zip(p, q, strict=True)]
                for p, q in zip(hi, lo, strict=True)
            ],
            dtype=object,
        )
        size = len(a)
        b = np.eye(size, dtype=object)
        for i in range(size):
            k = i + np.argmax(abs(a[i:, i]))
            if not a[k, i]:
                raise np.linalg.LinAlgError("singular boundary response")
            a[[k, i]], b[[k, i]] = a[[i, k]], b[[i, k]]
            pivot = a[i, i]
            a[i] /= pivot
            b[i] /= pivot
            for j in range(size):
                if j != i:
                    b[j] -= a[j, i] * b[i]
                    a[j] -= a[j, i] * a[i]
        return b


def _check(info):
    if info:
        raise np.linalg.LinAlgError(f"LAPACK boundary solve failed with info={info}")


def _factor(h, n, energy):
    # Reuse the binary64 factorization for each correction. The residual
    # kernel reads both input matrices, never this rounded subtraction.
    a = np.empty(h.shape, order="F")
    np.multiply(n, energy, out=a)
    np.subtract(h, a, out=a)
    if hasattr(lapack, "dsytrs"):
        work, info = lapack.dsytrf_lwork(len(h), lower=1)
        _check(info)
        factor, piv, info = lapack.dsytrf(a, lower=1, lwork=int(work), overwrite_a=True)

        def solve(rhs):
            return lapack.dsytrs(factor, piv, rhs, lower=1)

        def condition(norm):
            return lapack.dsycon(factor, piv, norm, lower=1)
    else:  # Older SciPy versions do not expose DSYTRS.
        factor, piv, info = lapack.dgetrf(a, overwrite_a=True)

        def solve(rhs):
            return lapack.dgetrs(factor, piv, rhs)

        def condition(norm):
            return lapack.dgecon(factor, norm)

    _check(info)

    def correction(rhs):
        result, info = solve(rhs)
        _check(info)
        return result

    return correction, condition


def _matrix(x):
    if not np.isrealobj(x):
        raise ValueError("expected real matrix")
    a = np.ascontiguousarray(x, dtype=np.float64)
    if a.ndim != 2 or min(a.shape) < 1 or not np.isfinite(a).all():
        raise ValueError("expected finite nonempty matrix")
    return a


def refine(h, n, s, energy=40e-6, *, iterations=3, jobs=1, correction=None, return_response=False):
    """Solve (H - E N) X = S.T and return the inverse of S X plus diagnostics.

    Energy is in MeV. Optional correction(rhs) solves the same system in the
    input basis, e.g. by a previously computed transformation and factorization.
    With return_response=True return X as a third result, rounded to binary64.
    """
    h, n, s = map(_matrix, (h, n, s))
    if (
        h.shape != n.shape
        or h.shape[0] != h.shape[1]
        or s.shape[1] != len(h)
        or len(s) > len(h)
        or not np.any(s)
        or not np.array_equal(h, h.T)
        or not np.array_equal(n, n.T)
        or not np.isfinite(energy)
        or not isinstance(iterations, int)
        or iterations < 0
        or not isinstance(jobs, int)
        or jobs < 1
    ):
        raise ValueError("invalid symmetric boundary system or refinement parameters")
    condition = None
    if correction is None:
        correction, condition = _factor(h, n, energy)
    rhs = np.ascontiguousarray(s.T)

    def step(b):
        delta = _matrix(correction(b.copy()))
        if delta.shape != rhs.shape:
            raise ValueError("correction returned the wrong shape")
        return delta

    x = step(rhs)
    dx = np.zeros_like(x)
    zeros = np.zeros((len(s), len(s)))
    diag = dict(iterations=iterations, solve_rcond=0.0)
    previous = initial = None
    for i in range(iterations + 1):
        r, dr, norm = _residual(h, n, energy, x, dx, rhs, jobs)
        relative = np.linalg.norm(r) / np.linalg.norm(rhs)
        backward = np.linalg.norm(r, np.inf) / (
            norm * np.linalg.norm(x, np.inf) + np.linalg.norm(rhs, np.inf)
        )
        hi, lo, _ = _residual(-s, s, 0.0, x, dx, zeros, 1)
        derivative = _inverse(hi, lo)
        if i == 0:
            if condition is not None:
                diag["solve_rcond"], info = condition(norm)
                _check(info)
            diag.update(initial_residual=relative, initial_backward_error=backward)
            initial = previous = derivative
        if i == iterations:
            break
        previous = derivative
        x, dx = _add(x, dx, step(r + dr))
    d = derivative.astype(float)

    def change(reference):
        return np.linalg.norm((derivative - reference).astype(float)) / np.linalg.norm(d)

    diag.update(
        refined_residual=relative,
        refined_backward_error=backward,
        derivative_change=change(initial),
        last_derivative_change=change(previous),
        derivative_asymmetry=change(derivative.T),
    )
    if not np.isfinite(list(diag.values())).all():
        raise ArithmeticError("nonfinite refinement diagnostics")
    if return_response:
        return d, diag, x + dx
    return d, diag
