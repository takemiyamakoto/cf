"""Antisymmetrized central and rank-two kernels for Jπ=2⁺."""

import ctypes
import math
import os
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import qmc

from . import four_body as fb
from . import pionless as nn

PAIRS = list(combinations(range(4), 2))
JAC = nn.jacobi(4)
DIFF = np.array([JAC[:, i] - JAC[:, j] for i, j in PAIRS])
INCOMING = [(np.eye(16)[0], nn._singlet(0))]
CHANNELS = {2: [0], 0: [0, 1, 2], 1: [1, 2]}


def states(spin):
    if spin == 2:
        return INCOMING
    if spin == 0:
        return nn.spin_states(4)
    if spin != 1:
        raise ValueError("invalid product spin")
    # m_S=0 triplet made from a three-body doublet and a spectator.
    result = []
    for k, (_, iso) in enumerate(nn.spin_states(4)):
        up = nn._doublet(k % 2)
        result.append((np.column_stack([-up[::-1], up]).ravel() / np.sqrt(2), iso))
    return result


def tensor_weights(spin):
    """Angular projection including the √15 D Gaussian moment, for J=M=2."""
    if spin not in (0, 1):
        raise ValueError("expected final spin 0 or 1")
    s, t = (np.array(x) for x in zip(*states(spin), strict=True))
    # Double spin flip gives 3 sin²θ exp(2iφ). Project onto (m_L,m_S)=(2,0)
    # then divide by <2 2 S 0|2 2> since the interaction is a scalar in J.
    cg = 1.0 if spin == 0 else math.sqrt(2 / 3)
    out = np.empty((len(s), 24, 6))
    idx = np.arange(16).reshape((2,) * 4)
    for p, perm in enumerate(permutations(range(4))):
        sign = (-1) ** sum(perm[i] > perm[j] for i, j in PAIRS)
        iso = INCOMING[0][1][idx.transpose(perm).ravel()]
        for k, (i, j) in enumerate(PAIRS):
            flip = (8 >> i) + (8 >> j)
            projected = (iso - iso[idx.swapaxes(i, j).ravel()]) / 2
            out[:, p, k] = sign * math.sqrt(72) / (24 * cg) * s[:, flip] * (t @ projected)
    return out


@lru_cache(maxsize=1)
def _library():
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "tensor.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_name("tensor.cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        lib = ctypes.CDLL(str(binary))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    lib.dwave.argtypes = [ctypes.c_int] * 4 + [f] * 7 + [i] + [f] * 3
    lib.insertion.argtypes = [ctypes.c_int] * 5 + [f] * 7 + [i] + [f] * 2
    lib.dwave.restype = lib.insertion.restype = None
    return lib


def _parallel(jobs, func, *args):
    with ThreadPoolExecutor(max_workers=jobs) as workers:
        list(workers.map(lambda i: func(i, jobs, *args), range(jobs)))


@dataclass
class Basis:
    a: np.ndarray
    labels: np.ndarray
    axis: np.ndarray
    contraction: csr_matrix
    spin: int

    def __post_init__(self):
        self.a = np.ascontiguousarray(self.a, dtype=float)
        self.labels = np.ascontiguousarray(self.labels, dtype=np.int32)
        self.axis = np.ascontiguousarray(self.axis, dtype=float)
        n = len(self.a)
        if (
            not n
            or self.a.shape != (n, 3, 3)
            or self.labels.shape != (n,)
            or self.axis.shape != (n, 3)
            or self.labels.min() < 0
            or self.labels.max() >= len(states(self.spin))
            or not np.isfinite(self.a).all()
            or not np.isfinite(self.axis).all()
            or not np.allclose(self.a, self.a.transpose(0, 2, 1))
            or np.min(np.linalg.eigvalsh(self.a)) <= 0
            or np.min(np.linalg.norm(self.axis, axis=1)) <= 0
        ):
            raise ValueError("invalid tensor basis")
        self.scale = (8 * np.linalg.det(self.a)) ** 0.75
        if self.spin != 2:
            variance = np.einsum("ni,nij,nj->n", self.axis, np.linalg.inv(self.a), self.axis) / 2
            self.scale /= variance

    def transformed(self):
        t, _ = nn.permutations_and_weights(4)
        return np.ascontiguousarray(t.transpose(0, 2, 1) @ self.a[:, None] @ t)


def central(basis, jobs, interaction=nn.INTERACTION):
    if basis.spin == 2:
        return nn.matrices(basis.a, basis.labels, interaction, states=INCOMING)
    t, w = nn.state_weights(4, states(basis.spin))
    v = np.ascontiguousarray(np.einsum("ni,pij->npj", basis.axis, t))
    count = len(basis.a)
    n = np.empty((count, count))
    h = np.empty_like(n)
    params = np.ascontiguousarray(interaction, dtype=float)
    if params.shape != (8,):
        raise ValueError("invalid central interaction")
    _parallel(
        jobs,
        _library().dwave,
        count,
        len(w),
        params,
        DIFF,
        basis.a,
        basis.transformed(),
        basis.axis,
        v,
        basis.scale,
        basis.labels,
        w,
        n,
        h,
    )
    return n, h


def insertion(d, s, cutoffs, jobs):
    if s.spin != 2 or d.spin not in (0, 1):
        raise ValueError("expected D bra and quintet S ket")
    ell = np.ascontiguousarray(cutoffs, dtype=float) ** 2 / 2
    if ell.ndim != 1 or not len(ell) or not np.isfinite(ell).all():
        raise ValueError("expected a vector of tensor cutoffs")
    v = np.zeros((len(d.a), len(s.a), len(ell)))
    _parallel(
        jobs,
        _library().insertion,
        *v.shape,
        ell,
        DIFF,
        d.a,
        s.transformed(),
        d.axis,
        d.scale,
        s.scale,
        d.labels,
        tensor_weights(d.spin),
        v,
    )
    return np.moveaxis(v, -1, 0)


def basis(intrinsic, widths, compact, seed, spin):
    a, labels, axis, rows, cols, data = [], [], [], [], [], []

    def add(matrix, label, direction, col, amp):
        rows.append(len(a))
        cols.append(col)
        data.append(amp)
        a.append(matrix)
        axis.append(direction)
        labels.append(label if spin != 2 else 0)

    col = 0
    for channel in CHANNELS[spin]:
        components, rot = intrinsic[channel]
        for width in widths:
            for block, label, amp in components:
                m = np.zeros((3, 3))
                m[:2, :2] = block
                m[2, 2] = width / fb.MASS[channel]
                add(rot.T @ m @ rot, label, rot[2], col, amp)
            col += 1
    if compact:
        directions = qmc.Sobol(3, seed=seed + 97).random_base2(math.ceil(math.log2(compact)))
        for k, (matrix, label) in enumerate(fb._distortions(compact, seed)):
            direction = 2 * directions[k] - 1
            add(matrix, label, direction, col, 1.0)
            col += 1
    return Basis(a, labels, axis, csr_matrix((data, (rows, cols)), shape=(len(a), col)), spin)


@dataclass
class Space:
    widths: np.ndarray
    thresholds: np.ndarray
    cutoffs: np.ndarray
    blocks: dict
    couplings: dict


def space(
    nd=10, nt=6, nr=22, compact=850, seed=13, largest=12.0, *, cutoffs=(1.29624, 1.0, 1.6), jobs=4
):
    if min(nd, nt, nr, jobs) < 1 or largest <= 0.60 or compact < 0:
        raise ValueError("invalid basis parameters")
    d, t, h = nn.deuteron(nd), nn.trinucleon(nt), nn.trinucleon(nt, True)
    intrinsic = list(fb._intrinsic(d, t, h))
    widths = 1 / np.geomspace(0.60, largest, nr) ** 2
    thresholds = np.array([2 * d.energy, t.energy, h.energy])
    blocks, couplings = {}, {}
    s = basis(intrinsic, widths, compact, seed, 2)
    for spin in (2, 0, 1):
        b = s if spin == 2 else basis(intrinsic, widths, compact, seed, spin)
        x = b.contraction
        blocks[spin] = tuple((x.T @ m) @ x for m in central(b, jobs))
        if spin != 2:
            couplings[spin] = np.array(
                [(x.T @ m) @ s.contraction for m in insertion(b, s, cutoffs, jobs)]
            )
    return Space(widths, thresholds, np.array(cutoffs), blocks, couplings)
