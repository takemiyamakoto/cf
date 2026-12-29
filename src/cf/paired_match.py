"""Two-word open-channel solve with analytic tails at a variable boundary."""

import ctypes
import os
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import mpmath
import numpy as np

from . import cluster_ladder as cl
from . import four_body as fb
from . import free_join, integral_match, paired_basis, radial_precision, shifted


@lru_cache(maxsize=1)
def _kernel():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "join.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-shared",
                "-fPIC",
                str(Path(__file__).with_name("join.cpp")),
                "-o",
                str(lib),
            ],
            check=True,
        )
        dll = ctypes.CDLL(str(lib))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    dll.definite.argtypes = [ctypes.c_int, f, f]
    dll.series.argtypes = [ctypes.c_int] * 3 + [f] * 3
    return dll


def _pair(x):
    hi = np.asarray(x, dtype=float)
    return hi, np.asarray(x - hi, dtype=float)


@lru_cache(maxsize=64)
def _radial(split, ell):
    mp = mpmath.mp.clone()
    mp.dps = 50
    w = list(map(mp.mpf, paired_basis.widths()))
    s = mp.mpf(float(split))
    moments = [
        [radial_precision._tails(mp, (u + v) / 2, s) for v in w[: i + 1]] for i, u in enumerate(w)
    ]
    return tuple(_pair(z) for z in free_join._forms(mp, w, s, ell, moments))


def _negative(a):
    return -a[0], -a[1]


def cut(u, split, *, center=shifted.ENERGY, product_start=None):
    """Subtract only the direct free-channel exterior from the uncut reduction."""
    if product_start is None:
        product_start = split
    if not all(np.isfinite(r) and r > 0 for r in (split, product_start)):
        raise ValueError("expected a positive matching radius")
    w = len(paired_basis.widths())
    channels = integral_match.channels(u.j)
    edge = np.zeros((len(channels) * w, len(channels), 2))
    entries = [tuple(z.copy() for z in pair) for pair in (*u.forms, *u.coefficients)]
    release = []
    for i, ch in enumerate(channels):
        b = slice(i * w, (i + 1) * w)
        mass, kinetic, point, g = _radial(product_start if ch else split, u.j if ch else 0)
        k = cl._sum(
            cl._product(kinetic, (fb.KAPPA[ch], 0.0)), cl._product(point, (fb.CHARGE[ch], 0.0))
        )
        t = (0.0, 0.0)
        if ch:
            t = cl._sum(
                (u.energies[ch], u.energy_low[ch]), (-2 * u.energies[0], -2 * u.energy_low[0])
            )
            if i <= 2:
                release.append(-t[0])

        def h(energy):
            return cl._sum(k, cl._product(mass, cl._sum(t, (-energy, 0.0))))

        for a, delta in zip(
            entries[:4],
            (mass, h(-35.0), h(center), cl._product(mass, (-shifted.STEP, 0.0))),
            strict=True,
        ):
            a[0][b, b], a[1][b, b] = cl._sum((a[0][b, b], a[1][b, b]), _negative(delta))
        edge[b, i] = np.stack(g, -1)
    return np.stack([np.stack(z, -1) for z in entries]), edge, np.array(release)


def select(j, cut_data, entrance, products):
    a, g, release = cut_data
    w = len(paired_basis.widths())
    for ids in (entrance, products):
        if not len(ids) or len(set(ids)) != len(ids) or min(ids) < 0 or max(ids) >= w:
            raise ValueError("bad open width selection")
    ids = np.concatenate([entrance] + [w * i + np.asarray(products) for i in range(1, j + 3)])
    return np.ascontiguousarray(a[:, ids[:, None], ids]), np.ascontiguousarray(g[ids]), release


def check(a):
    if (
        a.ndim != 4
        or len(a) < 2
        or not a.shape[1]
        or a.shape[1:] != (a.shape[1], a.shape[1], 2)
        or a.dtype != np.float64
    ):
        raise ValueError("invalid two-word matrix stack")
    diag = {}
    for name, matrix in zip(("norm", "energy"), a[:2], strict=True):
        x = np.empty(1)
        diag[name + "_failure"] = _kernel().definite(len(matrix), matrix.copy(order="C"), x)
        diag[name + "_pivot"] = float(x[0])
    return diag


def solve(j, split, selected):
    a, g, release = selected
    diag = check(a)
    if diag["norm_failure"] or diag["energy_failure"]:
        return None, diag
    if j not in (0, 2) or len(a) < 4 or g.shape != (a.shape[1], 3 + j, 2) or g.dtype != np.float64:
        raise ValueError("inconsistent channel boundary")
    g = np.ascontiguousarray(g)
    n, p = g.shape[:2]
    y = np.zeros((len(a) - 2, p, p, 2))
    if _kernel().series(n, p, len(y), np.ascontiguousarray(a[2:]), g, y):
        raise ArithmeticError("singular open-channel response")
    v = y[..., 0]
    diag["asymmetry"] = np.max(abs(v - v.transpose(0, 2, 1)))
    return shifted.Response(j, float(split), release, (v + v.transpose(0, 2, 1)) / 2), diag
