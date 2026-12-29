"""Couple spin and solid harmonics, retaining products of internal D waves."""

from functools import lru_cache
from itertools import combinations, permutations
from math import comb, factorial, sqrt

import numpy as np

from . import pionless as nn
from . import tensor_basis as tb

PERMS = list(permutations(range(4)))
ORDER = np.stack([np.arange(16).reshape((2,) * 4).transpose(p).ravel() for p in PERMS])
EX = np.stack([np.arange(16).reshape((2,) * 4).swapaxes(i, j).ravel() for i, j in tb.PAIRS])
SIGN = np.array([(-1) ** sum(p[i] > p[j] for i, j in tb.PAIRS) for p in PERMS])


# Degree-two vertices, no self contractions (traceless tensors).
def cycles(nodes):
    if not nodes:
        yield ()
        return
    for size in range(2, len(nodes) + 1):
        for tail in permutations(nodes[1:], size - 1):
            if size > 2 and tail[0] > tail[-1]:
                continue
            for rest in cycles([i for i in nodes[1:] if i not in tail]):
                yield ((nodes[0], *tail), *rest)


GRAPHS = [list(cycles(list(range(n)))) for n in range(6)]


def edges():
    rows = np.zeros((6, 22, 5, 2), np.int32)
    for n, graphs in enumerate(GRAPHS):
        for g, parts in enumerate(graphs):
            for c in parts:
                for i, j in zip(c, c[1:] + c[:1], strict=True):
                    rows[n, g, i] = [i, j]
    return rows


@lru_cache(maxsize=None)
def cg(a, m, b, n, j):
    """Condon–Shortley Clebsch–Gordan coefficient with total projection m+n."""
    M = m + n
    if abs(M) > j or abs(m) > a or abs(n) > b or not abs(a - b) <= j <= a + b:
        return 0.0

    def f(z):
        return factorial(int(z))

    scale = (2 * j + 1) * f(j + a - b) * f(j - a + b) * f(a + b - j) / f(a + b + j + 1)
    scale *= f(j + M) * f(j - M) * f(a - m) * f(a + m) * f(b - n) * f(b + n)
    val = 0
    for k in range(int(a + b - j) + 1):
        args = (k, a + b - j - k, a - m - k, b + n - k, j - b + m + k, j - a - n + k)
        if min(args) >= 0:
            den = 1
            for z in args:
                den *= f(z)
            val += (-1) ** k / den
    return sqrt(scale) * val


def _sym(n, m):
    return np.array([float(n / 2 - k.bit_count() == m) for k in range(2**n)]) / sqrt(
        comb(n, int(n / 2 - m))
    )


def _components(ell, s, j, m):
    for lz in range(-ell, ell + 1):
        sz = m - lz
        v = cg(ell, lz, s, sz, j)
        if abs(v) > 1.0e-14:
            yield ((lz + 2,) if ell else ()), sz, v


def _couple(a, b, j, m):
    for i in range(int(2 * a) + 1):
        u = a - i
        v = cg(a, u, b, m - u, j)
        if abs(v) > 1.0e-14:
            yield u, m - u, v


@lru_cache(maxsize=None)
def wave(J, key):
    """Coefficients indexed by m of each D factor and the four individual spins, M=J."""
    if key[0] == "dd":
        _, ell, r = key
        iso = nn._singlet(0)
        x = np.zeros((5,) * ((ell + r) // 2) + (16,))
        for u, v, c in _couple(1, 1, J, J):
            for a, i, f in _components(ell, 1, 1, u):
                for b, k, g in _components(r, 1, 1, v):
                    x[a + b] += c * f * g * np.kron(_sym(2, i), _sym(2, k))
        # Both isospin-singlet pairs are antisymmetric. The order of the
        # clusters can be interchanged after applying A4 for even J.
        return x.reshape(-1, 16), iso
    if key[0] == "three":
        _, label, ell, s = key
        iso = tb.states(0)[label][1]
        L = J
        x = np.zeros((5,) * ((ell + L) // 2) + (16,))
        for a, z, f in _components(L, s, J, J):
            for u, v, c in _couple(0.5, 0.5, s, z):
                for b, i, g in _components(ell, 1.5 if ell else 0.5, 0.5, u):
                    if ell:
                        w = _sym(3, i)
                    else:
                        w = nn._doublet(label % 2)
                        if i < 0:
                            w = -w[::-1]
                    x[b + a] += c * f * g * np.kron(w, _sym(1, v))
        return x.reshape(-1, 16), iso
    _, s, ell, label = key
    st, iso = tb.states(s)[label]
    x = np.zeros((5 if ell else 1, 16))
    for m, z, c in _components(ell, s, J, J):
        if s == 2:
            v = _sym(4, z)
        elif s == 1 and z:
            v = np.kron(nn._doublet(label % 2), [1.0, 0])
            if z < 0:
                v = -v[::-1]
        else:
            v = st
        x[m[0] if m else 0] = c * v
    return x, iso


def tensors():
    x, y, z = np.eye(3)
    u = x + 1j * y
    a = np.zeros((5, 3, 3), complex)
    a[2] = np.diag([-1.0, -1.0, 2.0]) / sqrt(12.0)
    a[4] = np.outer(u, u) / sqrt(8.0)
    a[3] = -(np.outer(u, z) + np.outer(z, u)) / sqrt(8.0)
    a[0] = a[4].conj()
    a[1] = -a[3].conj()
    return a


def _operators():
    # H_m(x) = x.T T_m x, Tr(T_m* T_n) = delta_mn / 2.
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    single = np.array(
        [[np.kron(np.kron(np.eye(2**i), p), np.eye(2 ** (3 - i))) for p in pauli] for i in range(4)]
    )
    return np.array(
        [
            np.einsum(
                "muv,uik,vkj->mij", 6 * tensors().conj(), single[i], single[j], optimize=True
            ).real
            for i, j in tb.PAIRS
        ]
    )


@lru_cache(maxsize=None)
def angular(a, b, tensor):
    """Angular trace of each diagram with the bra factors conjugated."""
    n = a + b + int(tensor)
    mats = [tensors().conj()] * a + [tensors()] * (n - a)
    val = np.ones((len(GRAPHS[n]),) + (5,) * n)
    for g, parts in enumerate(GRAPHS[n]):
        for c in parts:
            operands = []
            for p, i in enumerate(c):
                operands.extend([mats[i], [i, n + i, n + c[(p + 1) % len(c)]]])
            traces = np.einsum(*operands, sorted(c), optimize=True)
            if np.max(abs(traces.imag)) > 1e-13:
                raise ArithmeticError("unexpected complex diagram")
            val[g] *= traces.real.reshape(tuple(5 if k in c else 1 for k in range(n))) * (
                2 if len(c) == 2 else 2 ** len(c)
            )
    return val.reshape(len(val), 5**a, 5**b, 5 if tensor else 1)


def representatives(left, right):
    """Double cosets for a scalar permutation-invariant H and antisymmetric pair states."""

    def group(typ):
        return [
            p
            for p in PERMS
            if (
                p == (0, 1, 2, 3)
                or (
                    typ in ("dd", "three")
                    and sorted(p[:2]) == [0, 1]
                    and (typ == "dd" or p[2:] == (2, 3))
                )
            )
        ]

    w = np.zeros(24)
    seen = set()
    for i, p in enumerate(PERMS):
        if p in seen:
            continue
        cos = {tuple(r[p[u[j]]] for j in range(4)) for u in group(left) for r in group(right)}
        seen.update(cos)
        w[i] = len(cos)
    return w


def weights(J, keys, *, reduce=True):
    """[bra,ket,permutation,operator,graph] weights, with tensor graphs packed last."""
    values = [wave(J, key) for key in keys]
    out = np.zeros((len(keys), len(keys), 24, 270))
    op = _operators()
    groups = [[i for i, (s, _) in enumerate(values) if len(s) == 5**a] for a in range(3)]
    for a, left in enumerate(groups):
        if not left:
            continue
        u = np.array([values[i][0] for i in left])
        t = np.array([values[i][1] for i in left])
        tens = np.einsum("imk,pxkj->pimxj", u, op, optimize=True)
        for b, right in enumerate(groups):
            if not right:
                continue
            v = np.array([values[i][0] for i in right])[:, :, ORDER].transpose(0, 2, 1, 3)
            r = np.array([values[i][1] for i in right])[:, ORDER]

            def combine(x, y):
                return (
                    x.reshape(-1, y.shape[-2] * 16) @ y.reshape(-1, y.shape[-2] * 16).T
                ).reshape(*x.shape[:-2], len(right), 24)

            def iso(y):
                return np.einsum("iu,jpu->ijp", t, y, optimize=True)

            ti = iso(r)
            arr = np.zeros((len(left), len(right), 24, 270))
            g = angular(a, b, False)
            if len(g):
                coeff = np.einsum("gmnx,ims->igns", g, u, optimize=True)

                def scalar(y):
                    return combine(coeff, y).transpose(0, 2, 3, 1)

                so = scalar(v)
                sswap = [scalar(v[..., ex]) for ex in EX]
                tswap = [iso(r[..., ex]) for ex in EX]

                def put(k, z):
                    arr[..., 6 * k : 6 * k + len(g)] = z

                put(0, so * ti[..., None])
                for p, (i, j) in enumerate(tb.PAIRS):
                    put(1 + p, (so - sswap[p]) * (ti + tswap[p])[..., None] / 4)
                    put(7 + p, (so + sswap[p]) * (ti - tswap[p])[..., None] / 4)
                    pp = np.array([not (k & ((8 >> i) | (8 >> j))) for k in range(16)])
                    put(13 + p, so * iso(r * pp)[..., None])
                for p, ijk in enumerate(combinations(range(4), 3)):
                    ids = [tb.PAIRS.index(x) for x in combinations(ijk, 2)]
                    put(
                        19 + p,
                        (so - sum(sswap[k] for k in ids) / 3)
                        * (ti - sum(tswap[k] for k in ids) / 3)[..., None],
                    )
            h = angular(a, b, True)
            if len(h):
                for p, ex in enumerate(EX):
                    vec = np.einsum("gmnx,imxs->igns", h, tens[p], optimize=True)
                    arr[..., 138 + 22 * p : 138 + 22 * p + len(h)] = (
                        combine(vec, v).transpose(0, 2, 3, 1)
                        * (ti - iso(r[..., ex]))[..., None]
                        / 2
                    )
            arr[abs(arr) < 1.0e-13] = 0.0
            out[np.ix_(left, right)] = arr * SIGN[None, None, :, None] / 24
    if reduce:
        mult = {
            (a, b): representatives(a, b)
            for a in ("c", "three", "dd")
            for b in ("c", "three", "dd")
        }
        for i, x in enumerate(keys):
            for j, y in enumerate(keys):
                out[i, j] *= mult[x[0], y[0]][:, None]
    return out
