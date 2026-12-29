"""Four-body matrix elements for complete products of finite S,D spinors."""

import ctypes
import math
import os
import subprocess
import tempfile
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import qmc

from . import coupled_nn, intrinsic, solid
from . import four_body as fb
from . import pionless as nn
from . import tensor_basis as tb


@lru_cache(maxsize=3)
def _kernel(wide=False):
    if wide not in (True, False, "mixed"):
        raise ValueError("unknown kernel arithmetic")
    flags = []
    if wide:
        mode = "-DCF_MIXED" if wide == "mixed" else "-DCF_WIDE"
        flags = [mode, "-ffp-contract=off", "-fno-fast-math"]
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "solid.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                *flags,
                "-fPIC",
                "-shared",
                str(Path(__file__).with_name("solid.cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(binary))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    lib.wick.argtypes = [ctypes.c_int] * 6 + [f, i, i, f, f, f, i, f, i, f]
    lib.wick.restype = None
    return lib


def _shifts():
    a = []
    for triple in combinations(range(4), 3):
        for p in combinations(combinations(triple, 2), 2):
            x = tb.DIFF[[tb.PAIRS.index(pair) for pair in p]]
            a.append(nn.INTERACTION[7] * (x.T @ x))
    return np.array([*a, 0.5 * np.eye(3)])


@lru_cache(maxsize=10)
def _coefficients(J, keys, reduce):
    w = solid.weights(J, keys, reduce=reduce)
    active = np.any(w[..., 0:6], axis=-1).astype(np.int32)
    for i in range(6):
        strong = np.any(w[..., 138 + i * 22 : 138 + (i + 1) * 22], axis=-1)
        for offset in (1, 7, 13):
            strong |= np.any(w[..., 6 * (offset + i) : 6 * (offset + i + 1)], axis=-1)
        active += strong.astype(np.int32) << (1 + i)
    for i in range(10):
        idx = 6 * (13 + i)
        active += np.any(w[..., idx : idx + 6], axis=-1).astype(np.int32) << (7 + i)
    return w, active


def elements(rows, J, fit, jobs, *, reduce=True, start=0, compensated=False, wide=False):
    """Compute the lower triangle of N, H and the unit 2 fm four-body potential."""
    if not rows or not 0 <= start < len(rows) or jobs < 1 or J not in (0, 2):
        raise ValueError("invalid scattering matrix dimensions")
    keys = tuple(dict.fromkeys(row[1] for row in rows))
    labels = np.array([keys.index(row[1]) for row in rows], np.int32)
    n = len(rows)
    order = np.array([len(row[2]) for row in rows], np.int32)
    a = np.array([row[0] for row in rows], float)
    axes = np.zeros((n, 2, 3))
    if (
        a.shape != (n, 3, 3)
        or not np.isfinite(a).all()
        or not np.allclose(a, a.transpose(0, 2, 1))
        or np.min(np.linalg.eigvalsh(a)) <= 0
    ):
        raise ValueError("invalid Gaussian precision")
    for i, (_, key, dirs, *_) in enumerate(rows):
        if len(dirs) > 2 or len(solid.wave(J, key)[0]) != 5 ** len(dirs):
            raise ValueError("wrong number of solid harmonics")
        axes[i, : len(dirs)] = np.array(dirs).reshape(-1, 3)
        if (
            reduce
            and key[0] == "three"
            and (abs(a[i, 0, 1]) > 1.0e-13 or (dirs and abs(dirs[0][0] * dirs[0][1]) > 1.0e-13))
        ):
            raise ValueError("mixed triple needs full permutation sum")
    if np.max(abs((axes[:, 0] * axes[:, 1]).sum(axis=-1))) > 1.0e-12:
        raise ValueError("orthogonal harmonic axes required")
    s = (8 * np.linalg.det(a)) ** 0.75
    variance = np.einsum("nix,nxy,niy->ni", axes, np.linalg.inv(a), axes) / 2
    for k in range(2):
        keep = order > k
        if np.any(variance[keep, k] <= 0) or not np.isfinite(variance).all():
            raise ValueError("invalid harmonic axes")
        s[keep] /= variance[keep, k]
    t = nn.permutations_and_weights(4)[0].copy()
    t[0] = np.eye(3)
    raw = np.empty((n, 24, 15))
    raw[:, :, :9] = (t.transpose(0, 2, 1) @ a[:, None] @ t).reshape(n, 24, 9)
    raw[:, :, 9:] = (axes[:, None] @ t).reshape(n, 24, 6)
    params = np.array([*nn.INTERACTION, fit.strength, fit.cutoff**2 / 2])
    params[3] = fit.central
    params[4] = intrinsic.THREE_BODY
    params[6] = fit.central_cutoff**2 / 2
    arr = np.zeros((n, n, 3))
    w, active = _coefficients(J, keys, reduce)
    tb._parallel(
        jobs,
        _kernel(wide).wick,
        n,
        len(keys),
        start,
        int(compensated),
        raw,
        labels,
        order,
        params,
        tb.DIFF,
        _shifts(),
        solid.edges(),
        w,
        active,
        arr,
    )
    return s, arr


def _parts(st):
    for ell, c in [(0, st.s), (2, st.d)]:
        for a, idx, u, z in zip(c.widths, c.labels, c.axis, c.coeff, strict=True):
            yield ell, a, idx, u, z


def channel_rows(J, clusters, widths):
    """Each column is an antisymmetrized product with a single relative Gaussian."""
    d, t, h = clusters
    rot = np.array([[1, -1, 0, 0], [0, 0, 1, -1], [1, 1, -1, -1]], float) / np.array(
        [[math.sqrt(2)], [math.sqrt(2)], [2]]
    )
    rot = rot @ tb.JAC.T
    parts = list(_parts(d))
    pairs = list(combinations_with_replacement(range(len(parts)), 2))
    for k, w in enumerate(widths):
        for i, j in pairs:
            ell, x, _, _, f = parts[i]
            r, y, _, _, g = parts[j]
            a = rot.T @ np.diag([x.item(), y.item(), w]) @ rot
            dirs = [rot[p] for p, orbital in enumerate((ell, r)) if orbital]
            yield a, ("dd", ell, r), dirs, k, math.sqrt(3) * f * g * (1 if i == j else 2)
    for s in range(1 + int(J == 2)):
        for ch, st in enumerate((t, h), 1):
            for k, w in enumerate(widths):
                for ell, x, label, v, z in _parts(st):
                    a = np.diag([0.0, 0.0, w / fb.MASS[ch]])
                    a[:2, :2] = x
                    dirs = ([np.append(v, 0.0)] if ell else []) + (
                        [np.array([0.0, 0.0, 1.0])] if J else []
                    )
                    yield (
                        a,
                        ("three", int(label), ell, s),
                        dirs,
                        (2 * s + ch) * len(widths) + k,
                        2 * z,
                    )


def compact_rows(J, count, start, seed=13):
    if count == 0:
        return
    p = qmc.Sobol(3, seed=seed + 97).random_base2(math.ceil(math.log2(count)))
    for i, (a, label) in enumerate(fb._distortions(count, seed)):
        for s, ell in [(0, 0), (2, 2)] if J == 0 else [(2, 0), (0, 2), (1, 2), (2, 2)]:
            yield (
                a,
                ("c", s, ell, label if s != 2 else 0),
                [2 * p[i] - 1] if ell else [],
                start,
                1.0,
            )
            start += 1


def matrices(J, clusters, widths, count, fit, jobs, *, seed=13, reduce=True):
    nchan = (3 if J == 0 else 5) * len(widths)
    rows = [*channel_rows(J, clusters, widths), *compact_rows(J, count, nchan, seed)]
    scale, lower = elements(rows, J, fit, jobs, reduce=reduce)
    cols = [r[3] for r in rows]
    x = csr_matrix((np.array([r[4] for r in rows]) * scale, (np.arange(len(rows)), cols)))
    result = []
    for a in np.moveaxis(lower, -1, 0):
        z = a + a.T
        z[np.diag_indices_from(z)] *= 0.5
        y = (x.T @ z) @ x
        result.append((y + y.T) / 2)
    return np.array(result)


def states(nd, nt, jobs=1):
    fit = coupled_nn.calibrate()
    d = intrinsic.deuteron(fit, nd, widths=intrinsic.COMPACT_D[nd])
    t, h = (intrinsic.trimer(fit, nt, i, jobs=jobs, widths=intrinsic.COMPACT_T[nt]) for i in (0, 1))
    return fit, (d, t, h)
