"""Four-nucleon matrix of the regulated pair tensor between two D waves."""

import ctypes
import math
import os
import subprocess
import tempfile
from functools import lru_cache
from itertools import permutations
from pathlib import Path

import numpy as np

from . import pionless as nn
from . import tensor_basis as tb


@lru_cache(maxsize=1)
def _library():
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "tensor_dd.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_name("tensor_dd.cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(binary))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    lib.tensor_dd.argtypes = [ctypes.c_int] * 7 + [f] * 8 + [i] * 2 + [f] * 2
    lib.tensor_dd.restype = None
    return lib


def _aligned(spin, J):
    """Components C(2 0, S M | J M) |S M> along the pair axis, M≥0."""
    states = tb.states(spin)
    if spin == 0:
        return {0: np.array([s for s, _ in states])}
    if spin == 1:
        # M=0 has vanishing Clebsch–Gordan coefficient.
        up = np.array([np.kron(nn._doublet(k % 2), [1.0, 0.0]) for k in range(len(states))])
        return {1: -up / np.sqrt(2)}
    # The quintet is symmetric in the four spins. For J=2, the three
    # coefficients are (-2,-1,+2)/√14. For J=0 only M=0 contributes.
    coeff = [1 / np.sqrt(5)] if J == 0 else np.array([-2, -1, 2]) / np.sqrt(14)
    magnetization = np.array([2 - i.bit_count() for i in range(16)])
    return {
        m: c * (magnetization[None, :] == m) / np.sqrt(math.comb(4, 2 - m))
        for m, c in enumerate(coeff)
    }


@lru_cache(maxsize=None)
def weights(bra_spin, ket_spin, J=2):
    """Coupled angular integral, isospin projector and signed permutation weight."""
    if J != 2 and (J != 0 or bra_spin != 2 or ket_spin != 2):
        raise ValueError("expected J=2 or a pair of quintet D waves at J=0")
    left = _aligned(bra_spin, J)
    right = _aligned(ket_spin, J)
    t = np.array([iso for _, iso in tb.states(bra_spin)])
    r = np.array([iso for _, iso in tb.states(ket_spin)])
    out = np.zeros((len(t), len(r), 24, 6))
    if bra_spin + ket_spin < 2:
        out.setflags(write=False)
        return out
    idx = np.arange(16).reshape((2,) * 4)
    swaps = [idx.swapaxes(i, j).ravel() for i, j in tb.PAIRS]
    zz = [1 - 2 * (((idx.ravel() >> (3 - i)) ^ (idx.ravel() >> (3 - j))) & 1) for i, j in tb.PAIRS]
    for p, perm in enumerate(permutations(range(4))):
        sign = (-1) ** sum(perm[i] > perm[j] for i, j in tb.PAIRS)
        order = idx.transpose(perm).ravel()
        iso = r[:, order]
        for k, ex in enumerate(swaps):
            proj = t @ (iso - iso[:, ex]).T / 2
            ang = 0
            # σ_i·σ_j = 2 P^σ_ij − 1. Contributions at ±M are identical.
            for m in left.keys() & right.keys():
                s = right[m][:, order]
                op = (3 * zz[k] + 1) * s - 2 * s[:, ex]
                ang += (1 if m == 0 else 2) * (left[m] @ op.T)
            out[:, :, p, k] = (sign / 24) * (5 / (2 * J + 1)) * ang * proj
    # Remove roundoff at exact spin/isospin selection zeros.
    out[abs(out) < 1.0e-16] = 0
    out.setflags(write=False)
    return out


def _scale(basis):
    # A spin-two basis is also used for S waves. Normalize explicitly for
    # L=2 here, leaving the input, including any cached S-wave scale, intact.
    s = np.einsum("ni,nij,nj->n", basis.axis, np.linalg.inv(basis.a), basis.axis) / 2
    return (8 * np.linalg.det(basis.a)) ** 0.75 / s


def matrix(bra, ket, cutoffs, jobs, J=2):
    """D-wave tensor kernel per strength unit in fm², shape (ncutoff, nbra, nket)."""
    ell = np.asarray(cutoffs, dtype=float)
    if ell.ndim != 1 or not ell.size or np.any(ell < 0) or not np.isfinite(ell).all():
        raise ValueError("expected a vector of nonnegative tensor cutoffs")
    if not isinstance(jobs, (int, np.integer)) or jobs < 1:
        raise ValueError("expected a positive number of workers")
    ell = np.ascontiguousarray(ell**2 / 2)
    w = weights(bra.spin, ket.spin, J)
    data = np.zeros((len(bra.a), len(ket.a), len(ell)))
    if w.any():
        t, _ = nn.permutations_and_weights(4)
        v = np.ascontiguousarray(np.einsum("ni,pij->npj", ket.axis, t))
        left = _scale(bra)
        right = left if bra is ket else _scale(ket)
        tb._parallel(
            jobs,
            _library().tensor_dd,
            *data.shape,
            w.shape[1],
            int(bra is ket),
            ell,
            tb.DIFF,
            bra.a,
            ket.transformed(),
            bra.axis,
            v,
            left,
            right,
            bra.labels,
            ket.labels,
            w,
            data,
        )
    return np.moveaxis(data, -1, 0)
