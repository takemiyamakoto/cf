"""Direct four-body weak forms restricted in the physical channel coordinates."""

import ctypes
import os
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from . import cluster_ladder, solid, spinors
from . import pionless as nn
from . import tensor_basis as tb


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "interior.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("interior.cpp")),
                "-o",
                str(out),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(out))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    lib.interior_batch.argtypes = [ctypes.c_int] * 6 + [
        f,
        i,
        i,
        f,
        f,
        f,
        i,
        f,
        i,
        f,
        i,
        i,
        i,
        i,
        f,
        ctypes.c_int,
        f,
    ]
    lib.interior_batch.restype = None
    lib.probe.argtypes = [ctypes.c_int] * 2 + [f] * 6 + [i, ctypes.c_int, f, f]
    lib.probe.restype = None
    return lib


def _domains(rows, split):
    # Coordinates are mass-scaled, radii are physical distances in fm.
    u = np.array([1.0, 1.0, -1.0, -1.0]) @ tb.JAC.T / 2
    v = np.array([0.0, 0.0, 2 / np.sqrt(3.0)])
    axes = {"dd": u, "three": v, "c": np.zeros(3)}
    a = np.array([axes[r[1][0]] for r in rows])
    cuts = np.zeros((len(rows), 24, 4))
    if split is not None:
        if not np.isscalar(split) or not np.isfinite(split) or split <= 0:
            raise ValueError("expected a positive finite matching radius")
        rot = nn.permutations_and_weights(4)[0].copy()
        rot[0] = np.eye(3)
        cuts[:, :, :3] = np.einsum("ni,pij->npj", a, rot)
        cuts[:, :, 3] = split * np.any(a, axis=1)[:, None]
    return cuts


@lru_cache(maxsize=12)
def _nodes(count):
    if not isinstance(count, int) or not 5 <= count <= 256:
        raise ValueError("expected 5 to 256 Coulomb nodes")
    x, w = roots_legendre(count)
    # Map [0,1] to [0,1] with more nodes near a strongly squeezed pair.
    u = (1 - x) / 2
    return np.column_stack((1 - u * u, w * u))


def elements(rows, j, fit, split, *, jobs=1, nq=16, reduce=True):
    """Return normalized two-word norm and absolute Hamiltonian before contraction.

    A missing split computes the whole-space reference. Compact four-body
    distortions carry no channel separation and thus no cut of their own.
    """
    keys, labels, order, raw, params, scale = spinors._prepare(rows, j, fit, jobs, reduce, 0)
    w, active = spinors._coefficients(j, keys, reduce)
    first, count, parts = spinors._groups(rows, 0, w)
    n = len(rows)
    values = np.zeros((n, n, 4))
    tb._parallel(
        jobs,
        _kernel().interior_batch,
        n,
        len(keys),
        first,
        count,
        raw,
        labels,
        order,
        params,
        tb.DIFF,
        spinors._shifts(),
        solid.edges(),
        w,
        active,
        values,
        *parts,
        _domains(rows, split),
        nq,
        _nodes(nq),
    )
    return _normalize(values, scale)


def _normalize(values, scale, block=256):
    """Normalize only the computed triangle with bounded temporary storage.

    The J=2 production grid has 141 million matrix entries. Keeping Dekker
    products, their corrections and copies of entire triangles simultaneously
    would require many additional GiB. Work in tiles without changing the
    arithmetic for any retained element.
    """
    n = len(scale)
    result = tuple(tuple(np.empty((n, n)) for _ in range(2)) for _ in range(2))
    for start in range(0, n, block):
        a = slice(start, min(start + block, n))
        for prior in range(0, start + 1, block):
            b = slice(prior, min(prior + block, n))
            factor = cluster_ladder._product((scale[a, None], 0.0), (scale[None, b], 0.0))
            for k, matrix in enumerate(result):
                pair = cluster_ladder._product((values[a, b, k], values[a, b, k + 2]), factor)
                for tile, out in zip(pair, matrix, strict=True):
                    if start == prior:
                        tile = np.tril(tile) + np.tril(tile, -1).T
                    if not np.isfinite(tile).all():
                        raise ArithmeticError("nonfinite restricted integral")
                    out[a, b] = tile
                    if start != prior:
                        out[b, a] = tile.T
    return result


def probe(left, right, j, fit, split, *, permutation=0, nq=24):
    """Return unscaled individual spatial graphs in solid.cpp ordering."""
    if not isinstance(permutation, int) or not 0 <= permutation < 24:
        raise ValueError("invalid ket permutation")
    rows = [left, right]
    _, _, order, raw, params, _ = spinors._prepare(rows, j, fit, 1, False, 0)
    domains = _domains(rows, split)
    cuts = np.array([domains[0, 0], domains[1, permutation]])
    out = np.zeros(276)
    _kernel().probe(
        *order,
        raw[0, 0],
        raw[1, permutation],
        cuts,
        params,
        tb.DIFF,
        spinors._shifts(),
        solid.edges(),
        nq,
        _nodes(nq),
        out,
    )
    return out
