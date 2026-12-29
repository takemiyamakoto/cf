"""Signed block LDLᵀ solves for nested leading sections of an indefinite pencil."""

from dataclasses import dataclass
from operator import index

import numpy as np
from scipy.linalg import ldl, solve_triangular

ENERGY = 40e-6


@dataclass
class _Pivot:
    start: int
    stop: int
    perm: np.ndarray
    lower: np.ndarray
    pairs: np.ndarray
    rotations: np.ndarray
    values: np.ndarray

    def apply(self, b, transpose=False):
        """Apply |Λ|^(-1/2) Q.T L^(-1) P, or its transpose."""
        scale = 1 / np.sqrt(abs(self.values))
        if not transpose:
            x = solve_triangular(
                self.lower, b[self.perm], lower=True, unit_diagonal=True, check_finite=False
            )
            if len(self.pairs):
                x[self.pairs] = self.rotations.transpose(0, 2, 1) @ x[self.pairs]
            return scale[:, None] * x
        y = scale[:, None] * b
        if len(self.pairs):
            y[self.pairs] = self.rotations @ y[self.pairs]
        x = solve_triangular(
            self.lower, y, lower=True, trans="T", unit_diagonal=True, check_finite=False
        )
        y[self.perm] = x
        return y


def _pivot(a, start):
    # The Bunch-Kaufman factorization permits 1x1 and 2x2 pivots of either sign.
    lu, d, perm = ldl(a, lower=True, check_finite=False)
    pairs = np.flatnonzero(d.diagonal(-1))[:, None] + np.array([0, 1])
    values = d.diagonal().copy()
    rotations = np.empty((0, 2, 2))
    if len(pairs):
        v, rotations = np.linalg.eigh(d[pairs[:, :, None], pairs[:, None, :]])
        values[pairs] = v
    if np.any(values == 0) or not np.isfinite(values).all():
        raise np.linalg.LinAlgError("singular signed pivot")
    lower = np.asfortranarray(lu[perm])
    return _Pivot(start, start + len(a), perm, lower, pairs, rotations, values)


@dataclass
class Factor:
    scaling: np.ndarray
    signs: np.ndarray
    offdiag: np.ndarray
    panels: list
    stops: tuple
    energy: float

    def _prefix(self, size):
        if size not in self.stops:
            raise ValueError("dimension must be one of the requested stops")
        return [p for p in self.panels if p.stop <= size]

    def transform(self, rhs, transpose=False):
        """Apply T = C^(-1) scaling or T.T on a requested prefix."""
        if not np.isrealobj(rhs):
            raise ValueError("real right-hand side required")
        b = np.asarray(rhs, dtype=float)
        if b.ndim not in (1, 2) or not np.isfinite(b).all():
            raise ValueError("invalid right-hand side")
        size = len(b)
        active = self._prefix(size)
        x = b.reshape(size, -1).copy()
        scale = self.scaling[:size, None]
        if not transpose:
            x *= scale
            for p in active:
                a, z = p.start, p.stop
                if a:
                    x[a:z] -= self.offdiag[a:z, :a] @ x[:a]
                x[a:z] = p.apply(x[a:z])
        else:
            for p in reversed(active):
                a, z = p.start, p.stop
                if z < size:
                    x[a:z] -= self.offdiag[z:size, a:z].T @ x[z:]
                x[a:z] = p.apply(x[a:z], transpose=True)
            x *= scale
        return x.reshape(b.shape)

    def solve(self, rhs):
        """Compute T.T J T rhs, using len(rhs) to select a leading section."""
        y = self.transform(rhs)
        y *= self.signs[: len(y)].reshape((-1,) + (1,) * (y.ndim - 1))
        return self.transform(y, transpose=True)

    def stats(self, stop):
        """Describe pivots in scaled coordinates. Pivot size is not a condition number."""
        active = self._prefix(stop)
        pivots = np.concatenate([abs(p.values) for p in active])
        scale = self.scaling[:stop]
        return dict(
            dimension=stop,
            panels=len(active),
            negative_modes=int(np.count_nonzero(self.signs[:stop] < 0)),
            two_by_two=sum(len(p.pairs) for p in active),
            min_abs_pivot=pivots.min(),
            max_abs_pivot=pivots.max(),
            scaling_span=scale.max() / scale.min(),
        )

    def check(self, h, n, stop, vectors=3):
        """Relative Frobenius residual on reproducible signed-system probes."""
        self._prefix(stop)
        if vectors < 1 or h.shape != n.shape or h.shape[0] != h.shape[1] or len(h) < stop:
            raise ValueError("invalid probe inputs")
        q = np.random.default_rng(7223).normal(size=(stop, vectors))
        x = self.transform(q, transpose=True)
        ax = h[:stop, :stop] @ x - self.energy * (n[:stop, :stop] @ x)
        r = self.transform(ax) - self.signs[:stop, None] * q
        return np.linalg.norm(r) / np.linalg.norm(q)


def factor(h, n, stops, energy=ENERGY, *, block=384):
    """Form scaled (H - E N) = C J C.T, pivoting within each requested section.

    Only strict lower off-diagonal panels of C are stored in offdiag. The
    diagonal panels retain permutations, unit triangular factors and 2x2 rotations.
    """
    h, n = np.asarray(h), np.asarray(n)
    stops = tuple(map(index, stops))
    block = index(block)
    if (
        not stops
        or block < 1
        or not np.isfinite(energy)
        or h.ndim != 2
        or h.shape != n.shape
        or h.shape != (stops[-1], stops[-1])
        or any(x >= y for x, y in zip((0,) + stops[:-1], stops, strict=True))
        or not np.isrealobj(h)
        or not np.isrealobj(n)
        or not np.array_equal(h, h.T)
        or not np.array_equal(n, n.T)
    ):
        raise ValueError("invalid symmetric pencil, stops or block size")
    h, n = np.asarray(h, dtype=float), np.asarray(n, dtype=float)
    diagonal = np.maximum(abs(h.diagonal() - energy * n.diagonal()), abs(n.diagonal()))
    scaling = 1 / np.sqrt(np.where(diagonal > 0, diagonal, 1.0))
    signs = np.empty(len(h))
    w = np.zeros(h.shape)
    panels = []
    a = 0
    for end in stops:
        while a < end:
            z = min(a + block, end)
            while True:
                # Left-looking update, one dense BLAS product per panel.
                # Include all remaining rows to reuse each panel at later stops.
                panel = (h[a:, a:z] - energy * n[a:, a:z]) * scaling[a:z]
                panel *= scaling[a:, None]
                if a:
                    panel -= w[a:, :a] @ (w[a:z, :a] * signs[:a]).T
                size = z - a
                if not np.isfinite(panel).all():
                    raise ArithmeticError("nonfinite Schur panel")
                try:
                    pivot = _pivot(panel[:size], a)
                    d = np.sign(pivot.values)
                    if z < len(h):
                        coupling = pivot.apply(panel[size:].T).T * d
                        if not np.isfinite(coupling).all():
                            raise np.linalg.LinAlgError("nonfinite signed coupling")
                        if z < end and np.max(abs(coupling)) > 1e4 * max(
                            1, np.sqrt(np.max(abs(panel)))
                        ):
                            raise np.linalg.LinAlgError("excessive growth at internal boundary")
                        w[z:, a:z] = coupling
                    break
                except np.linalg.LinAlgError as exc:
                    if z == end:
                        raise np.linalg.LinAlgError(f"singular prefix ending at {end}") from exc
                    # A singular artificial boundary need not be a singular
                    # requested prefix. Let the pivoting span more rows.
                    z = min(end, z + block)
            signs[a:z] = d
            panels.append(pivot)
            a = z
    return Factor(scaling, signs, w, panels, stops, energy)
