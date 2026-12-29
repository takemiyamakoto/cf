"""Two-word matrix products and extraction of a collision pencil."""

import ctypes
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from . import cluster_ladder as cl
from . import tensor_basis


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "math.so"
        flags = ["-framework", "Accelerate"] if sys.platform == "darwin" else []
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
                *flags,
                "-o",
                str(lib),
            ],
            check=True,
        )
        dll = ctypes.CDLL(str(lib))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    dll.unpack.argtypes = [ctypes.c_int] * 5 + [ctypes.c_double] * 2 + [i, f, f, f]
    dll.accurate.argtypes = [ctypes.c_int] * 5 + [f] * 6
    dll.unpack.restype = dll.accurate.restype = None
    return dll


def pencil(a, ids, energy, jobs):
    ids = np.ascontiguousarray(ids, np.int32)
    if (
        ids.ndim != 1
        or not len(ids)
        or a.shape != (len(a), len(a), 4)
        or min(ids) < 0
        or max(ids) >= len(a)
        or jobs < 1
    ):
        raise ValueError("invalid nuclear subset")
    e = (0.0, 0.0) if energy is None else energy
    h = np.empty((len(ids), len(ids)))
    low = np.empty_like(h)
    tensor_basis._parallel(
        jobs, _kernel().unpack, len(h), len(a), int(energy is None), *e, ids, a, h, low
    )
    return h, low


def dot(a, b, jobs=1):
    m, k = a[0].shape
    n = b[0].shape[1]
    if (
        len(a) != 2
        or len(b) != 2
        or a[1].shape != (m, k)
        or b[0].shape != (k, n)
        or b[1].shape != (k, n)
        or min(k, n, m, jobs) < 1
    ):
        raise ValueError("incompatible shapes or no workers")
    if k < 160 or m < 40:
        return cl._matmul(a, b, jobs)
    buf = [np.ascontiguousarray(x, dtype=float) for x in (*a, b[0].T, b[1].T)]
    y = np.empty((m, n))
    dy = np.empty_like(y)
    tensor_basis._parallel(min(jobs, (m + 95) // 96), _kernel().accurate, m, k, n, *buf, y, dy)
    if not np.isfinite(y).all() or not np.isfinite(dy).all():
        raise ArithmeticError("nonfinite product")
    return y, dy
