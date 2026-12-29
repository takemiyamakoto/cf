"""Construct and evaluate a trial vector at a failed interior overlap pivot."""

import argparse
from pathlib import Path

import numpy as np
from scipy.linalg import lapack
from threadpoolctl import threadpool_limits

from . import cluster_ladder, paired_basis, paired_math, paired_reduction, study


def quadratic(a, vector, jobs=1):
    """Evaluate vᵀ(N_hi + N_lo)v using two-word products for both contractions."""
    hi, lo = a
    v = np.ascontiguousarray(vector, dtype=float)
    if (
        v.ndim != 1
        or not v.size
        or hi.shape != (len(v), len(v))
        or hi.shape != lo.shape
        or jobs < 1
        or not np.all(np.isfinite(v))
    ):
        raise ValueError("inconsistent quadratic form")
    x = v[:, None], np.zeros((len(v), 1))
    y = cluster_ladder._matmul((hi, lo), x, jobs)
    z = cluster_ladder._matmul(tuple(c.T for c in x), y, 1)
    if not all(np.isfinite(c).all() for c in z):
        raise ArithmeticError("nonfinite witness quadratic")
    return tuple(float(c[0, 0]) for c in z)


def witness(a, jobs=1):
    """Use a binary64 factorization only to propose the trial vector.

    The returned vector uses the supplied ordering and has zero entries
    after the first failed pivot. The sign test evaluates the original
    two-word metric without using the triangular factor.
    """
    hi, lo = a
    if hi.ndim != 2 or not len(hi) or hi.shape != (len(hi), len(hi)) or hi.shape != lo.shape:
        raise ValueError("expected two square overlap arrays")
    tri, info = lapack.dpotrf(hi, lower=1, clean=False)
    if info <= 0:
        raise ArithmeticError("no failed Cholesky pivot")
    i = info - 1
    v = np.zeros(len(hi))
    v[i] = 1.0
    if i:
        # The leading i rows and columns were successfully factored.
        x, status = lapack.dpotrs(tri[:i, :i], -hi[:i, i].copy(), lower=1, overwrite_b=True)
        if status:
            raise ArithmeticError("invalid leading solve")
        v[:i] = x
    del tri
    q, dq = quadratic((hi[:info, :info], lo[:info, :info]), v[:info], jobs)
    scale = float(v @ v)
    row = dict(
        interior_dimension=len(v),
        failed_pivot=info,
        coefficient_norm_sq=scale,
        quadratic_hi=q,
        quadratic_lo=dq,
        rayleigh=(q + dq) / scale,
        negative=(q + dq) < 0,
    )
    return row, v


def inspect(
    matrix, j=2, closed=10, compact=paired_basis.COMPACT, jobs=1, *, stored=paired_basis.COMPACT
):
    """Inspect closed and compact coordinates before any radial matching."""
    if j not in (0, 2) or jobs < 1:
        raise ValueError("invalid spin or worker count")
    order = paired_reduction.subset(j, len(matrix), closed, compact, stored)
    m = (3 + j) * len(paired_basis.widths())
    ids = order[m:]
    a = paired_math.pencil(matrix, ids, None, jobs)
    row, v = witness(a, jobs)
    full = np.zeros(len(matrix))
    full[ids] = v
    return dict(J=j, closed=closed, compact=compact, open_dimension=m, **row), full


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path, help="uncut assembled .npy matrix")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--vector", type=Path, help="save witness in the original assembly order")
    parser.add_argument("--spin", type=int, choices=(0, 2), default=2)
    parser.add_argument("--closed", type=int, default=10)
    parser.add_argument("--compact", type=int, default=paired_basis.COMPACT)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    with threadpool_limits(limits=1):
        matrix = np.load(args.matrix, mmap_mode="r", allow_pickle=False)
        row, v = inspect(matrix, args.spin, args.closed, args.compact, args.jobs)
        args.out.parent.mkdir(exist_ok=True, parents=True)
        study.save_csv(args.out, [row])
        if args.vector:
            args.vector.parent.mkdir(exist_ok=True, parents=True)
            np.save(args.vector, v)


if __name__ == "__main__":
    main()
