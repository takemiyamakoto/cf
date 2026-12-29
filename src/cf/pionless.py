"""Finite-cutoff pionless EFT in an antisymmetrized correlated-Gaussian basis."""

import ctypes
import math
import os
import subprocess
import tempfile
from dataclasses import dataclass
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

# Avraham & Bazak, arXiv:2509.11180, Eqs. 1–3 and Table I. MeV and fm.
KIN = 41.47 / 2
COULOMB = 1.44
INTERACTION = (KIN, COULOMB, -31.246, -67.599, 16.4, 1.11479**2 / 2, 1.29624**2 / 2, 1.78885**2 / 2)


def jacobi(n):
    """Orthonormal rows, CM removed. The third coordinate in 3+1 is √(3/4) R."""
    t = np.zeros((n - 1, n))
    for i in range(1, n):
        t[i - 1, :i] = 1
        t[i - 1, i] = -i
        t[i - 1] /= math.sqrt(i * (i + 1))
    return t


def _doublet(triplet):
    # Couple spins 1 and 2 to s12=0 or 1, then to total 1/2, m=+1/2.
    v = np.zeros(8)
    if triplet:
        v[[1, 2, 4]] = np.array([2, -1, -1]) / math.sqrt(6)
    else:
        v[[2, 4]] = np.array([1, -1]) / math.sqrt(2)
    return v


def _singlet(triplet):
    up = _doublet(triplet)
    # The doublet's m=-1/2 component is minus the spin-flipped vector.
    return np.column_stack([up[::-1], up]).ravel() / math.sqrt(2)


def spin_states(n):
    """List of spin and isospin tensors. A proton has isospin index 0."""
    if n == 2:
        return [(np.eye(4)[0], np.array([0.0, 1.0, -1.0, 0.0]) / math.sqrt(2))]
    if n == 3:
        return [
            (_doublet(s), _doublet(1 - s)[::direction]) for direction in (-1, 1) for s in (0, 1)
        ]
    if n != 4:
        raise ValueError("only two, three and four nucleons supported")
    # First four are p+triton and n+helion, final two are compact total T=0.
    # The last, spin-triplet pairs and isospin singlets, is also the dd channel.
    return [
        (_singlet(s), np.kron(_doublet(1 - s)[::direction], np.eye(2)[i]))
        for i, direction in enumerate((-1, 1))
        for s in (0, 1)
    ] + [(_singlet(s), _singlet(1 - s)) for s in (0, 1)]


@lru_cache(maxsize=None)
def permutations_and_weights(n):
    """Spin/isospin expectation values with the idempotent antisymmetrizer."""
    return state_weights(n, spin_states(n))


def state_weights(n, states):
    """Central operator weights for a specified spin/isospin basis."""
    spin, iso = (np.array(x) for x in zip(*states, strict=True))
    pairs = list(combinations(range(n), 2))
    perms = list(permutations(range(n)))
    count = len(spin)
    w = np.zeros((count, count, len(perms), 23))
    transforms = np.zeros((len(perms), 3, 3))
    t = jacobi(n)
    array = np.arange(2**n).reshape((2,) * n)
    exchange = {p: array.swapaxes(*p).ravel() for p in pairs}
    pp = [((array.ravel() >> (n - 1 - i)) & 1) == 0 for i in range(n)]
    for k, perm in enumerate(perms):
        # Reorder particle-coordinate axes in both Gaussian and spin tensors.
        transforms[k] = np.eye(3)
        transforms[k, : n - 1, : n - 1] = t[:, perm] @ t.T
        v = array.transpose(perm).ravel()
        sr = spin[:, v]
        tr = iso[:, v]
        so = spin @ sr.T
        to = iso @ tr.T
        sign = (-1) ** sum(perm[i] > perm[j] for i, j in pairs)
        out = w[:, :, k, :]
        out[:, :, 0] = so * to
        swap_s = {ij: spin @ sr[:, ex].T for ij, ex in exchange.items()}
        swap_t = {ij: iso @ tr[:, ex].T for ij, ex in exchange.items()}
        for m, ij in enumerate(pairs):
            i, j = ij
            out[:, :, 1 + m] = (so - swap_s[ij]) * (to + swap_t[ij]) / 4
            out[:, :, 7 + m] = (so + swap_s[ij]) * (to - swap_t[ij]) / 4
            out[:, :, 13 + m] = so * (iso @ (tr * (pp[i] & pp[j])).T)
        for m, ijk in enumerate(combinations(range(n), 3)):
            sub = list(combinations(ijk, 2))
            out[:, :, 19 + m] = (so - sum(swap_s[x] for x in sub) / 3) * (
                to - sum(swap_t[x] for x in sub) / 3
            )
        out *= sign / len(perms)
    return transforms, w


@lru_cache(maxsize=1)
def kernel():
    """Build the small integral kernel locally when regenerating nuclear matrices."""
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "gaussian.so"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                "-fPIC",
                "-shared",
                str(Path(__file__).with_name("gaussian.cpp")),
                "-o",
                str(binary),
            ],
            check=True,
        )
        dll = ctypes.CDLL(str(binary))
    func = dll.integrate
    f64 = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i32 = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    func.argtypes = [ctypes.c_int] * 4 + [f64] * 5 + [i32] + [f64] * 3
    func.restype = None
    return func


def matrices(a, labels, interaction=INTERACTION, *, states=None):
    """Projected overlap and Hamiltonian, SI-independent units of fm and MeV."""
    a = np.asarray(a, dtype=float)
    size, dim, _ = a.shape
    n = dim + 1
    transform, w = permutations_and_weights(n) if states is None else state_weights(n, states)
    labels = np.ascontiguousarray(labels, dtype=np.int32)
    params = np.ascontiguousarray(interaction, dtype=float)
    if (
        labels.shape != (size,)
        or size == 0
        or labels.min() < 0
        or labels.max() >= w.shape[0]
        or params.shape != (8,)
        or a.shape != (size, dim, dim)
        or not np.isfinite(a).all()
        or not np.allclose(a, a.swapaxes(1, 2))
        or np.min(np.linalg.eigvalsh(a)) <= 0
    ):
        raise ValueError("invalid Gaussian, spin state or interaction")
    coords = jacobi(n)
    diff = np.zeros((6, 3))
    for i, (u, v) in enumerate(combinations(range(n), 2)):
        diff[i, :dim] = coords[:, u] - coords[:, v]
    full = np.tile(np.eye(3), (size, 1, 1))
    full[:, :dim, :dim] = a
    trans = np.ascontiguousarray(transform.transpose(0, 2, 1) @ full[:, None] @ transform)
    norms = (8 * np.linalg.det(full)) ** 0.75
    overlap = np.empty((size, size))
    h = np.empty_like(overlap)
    kernel()(
        n, size, len(transform), len(w), params, diff, full, trans, norms, labels, w, overlap, h
    )
    return overlap, h


def orthogonalizer(n, tol):
    vals, vecs = eigh(n)
    if vals[0] < -1e-8 * vals[-1]:
        raise ArithmeticError(f"negative norm eigenvalue {vals[0]}")
    keep = vals > tol * vals[-1]
    return vecs[:, keep] / np.sqrt(vals[keep])


@dataclass
class Cluster:
    widths: np.ndarray
    labels: np.ndarray
    coeff: np.ndarray
    energy: float


def ground(widths, labels, interaction=INTERACTION):
    n, h = matrices(widths, labels, interaction)
    x = orthogonalizer(n, 1e-11)
    en, v = eigh(x.T @ h @ x, subset_by_index=(0, 0))
    return Cluster(np.array(widths), np.asarray(labels), x @ v[:, 0], float(en[0]))


def deuteron(count):
    a = (1 / np.geomspace(0.36, 12.0, count) ** 2)[:, None, None]
    return ground(a, np.zeros(count, dtype=int))


def trinucleon(count, helion=False, interaction=INTERACTION):
    """Fixed-pair doublet Jacobi products, antisymmetrized before diagonalization."""
    widths = []
    labels = []
    for b in np.geomspace(0.47, 5.4, count):
        for c in np.geomspace(0.5, 5.9, count):
            for spin in (0, 1):
                labels.append(2 * int(helion) + spin)
                widths.append(np.diag([1 / b**2, 1 / c**2]))
    return ground(widths, labels, interaction)
