"""Two-word contraction preserving the complete finite intrinsic product space."""

import ctypes
import math
import os
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.linalg import solve

from . import cluster_ladder as cl
from . import spinor_study, tensor_basis


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "basis.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        dll = ctypes.CDLL(str(lib))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    dll.product.argtypes = [ctypes.c_int] * 7 + [f] * 6
    dll.scale_rows.argtypes = [ctypes.c_int] * 4 + [f] * 3
    dll.product.restype = dll.scale_rows.restype = None
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    dll.gather.argtypes = dll.place.argtypes = [ctypes.c_int] * 6 + [i, i, f, f]
    dll.gather.restype = dll.place.restype = None
    return dll


def _dual(c, lo):
    # Ground coordinate in the complete basis, C^T p = e_0.
    unit = np.eye(len(c))[:, :1]
    p = solve(c.T, unit)
    dp = np.zeros_like(p)
    for _ in range(2):
        v = cl._matmul((c.T, lo.T), (p, dp), 1)
        delta = cl._sum((unit, 0.0), (-v[0], -v[1]))
        p, dp = cl._sum((p, dp), (solve(c.T, delta[0]), 0.0))
    return p[:, 0], dp[:, 0]


def vectors(spec, corrections, dd):
    c = spec.coeff
    hi, lo = c[:, 0], corrections[:, 0]
    p, q = _dual(c, corrections)
    if dd:
        i, j = np.triu_indices(len(c))
        # Treat the high part and the square-root remainder as a single constant.
        factor = (math.sqrt(3), 1.0035084221806903e-16)
        inverse = (math.sqrt(3) / 3, 3.345028073935634e-17)
        g = cl._product(cl._product((hi[i], lo[i]), (hi[j], lo[j])), factor)
        g = tuple(v * np.where(i == j, 1.0, 2.0) for v in g)
        dual = cl._product(cl._product((p[i], q[i]), (p[j], q[j])), inverse)
    else:
        g = (2 * hi, 2 * lo)
        dual = (p / 2, q / 2)
    return np.stack(g, -1), np.stack(dual, -1)


@lru_cache(maxsize=8)
def rotation(k, ell):
    w = spinor_study.radial_widths()[:k]
    gram = (2 * np.sqrt(w[:, None] * w) / (w[:, None] + w)) ** (ell + 1.5)
    r = np.linalg.inv(np.linalg.cholesky(gram))
    return np.stack((r, np.zeros_like(r)), -1)


def transform(a, scale, spec, low, k, ell, dd, jobs):
    src = np.ascontiguousarray(a)
    scale = np.ascontiguousarray(scale, dtype=float)
    g, p = vectors(spec, low[1], dd)
    d = len(g)
    pivot = int(np.abs(p[:, 0]).argmax())
    w = len(src) // d
    if (
        not 0 < k <= min(w, 15)
        or src.dtype != float
        or src.ndim != 3
        or src.shape[2] != 4
        or len(src) != w * d
        or scale.shape != (w * d,)
        or jobs < 1
        or not np.all(scale > 0)
    ):
        raise ValueError("invalid product dimensions")
    dest = np.empty((w + k * (d - 1), src.shape[1], 4))
    tensor_basis._parallel(
        jobs,
        _kernel().product,
        src.shape[1],
        d,
        w,
        k,
        pivot,
        scale,
        g,
        p,
        rotation(k, ell),
        src,
        dest,
    )
    return dest


def rescale(a, scale, jobs):
    src = np.ascontiguousarray(a)
    scale = np.ascontiguousarray(scale, dtype=float)
    if (
        src.dtype != float
        or src.ndim != 3
        or src.shape[2] != 4
        or scale.shape != (len(src),)
        or jobs < 1
    ):
        raise ValueError("invalid compact dimensions")
    dest = np.empty_like(src)
    tensor_basis._parallel(jobs, _kernel().scale_rows, src.shape[1], len(src), scale, src, dest)
    return dest
