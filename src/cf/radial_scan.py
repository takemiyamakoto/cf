"""Reuse an interior elimination for different open widths and radial interfaces."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import cholesky, solve_triangular

from . import expanded, precision, radial_precision, shifted
from . import integral_match as im

ADDED = 1 / np.geomspace(0.60, 12.0, 29)[[17, 13, 19, 9, 15]] ** 2


@dataclass
class Interior:
    j: int
    widths: np.ndarray
    energies: np.ndarray
    dimension: int
    forms: tuple
    coefficients: np.ndarray

    def subset(self, count):
        if not 1 <= count <= len(self.widths):
            raise ValueError("requested open width outside assembly")
        ids = (len(self.widths) * np.arange(3 + self.j)[:, None] + np.arange(count)).ravel()
        ix = np.ix_(ids, ids)
        return Interior(
            self.j,
            self.widths[:count],
            self.energies,
            self.dimension,
            tuple(a[ix] for a in self.forms),
            self.coefficients[:, ix[0], ix[1]],
        )

    def check(self, split):
        return im.interface_check(self.j, self.widths, self.energies, self.forms, split)

    def solve(self, split):
        """Solve the open polynomial recurrence after checking the full metric."""
        ma, mb = self.check(split)
        if not (ma > 0 and mb > 0):
            raise ArithmeticError("indefinite radial correction")
        z = np.zeros_like(self.coefficients[0])
        edge = expanded.direct_match(
            self.j,
            z,
            z,
            self.widths,
            self.energies,
            [],
            split=split,
            interval=radial_precision.radial_interval,
        )
        m = len(z)
        a = edge.h - shifted.ENERGY * edge.n
        b = -shifted.STEP * edge.n
        a[-m:, -m:] += self.coefficients[0]
        b[-m:, -m:] += self.coefficients[1]
        x = [np.linalg.solve(a, edge.s.T)]
        for k in range(1, len(self.coefficients)):
            rhs = -b @ x[-1]
            for i in range(2, k + 1):
                rhs[-m:] -= self.coefficients[i] @ x[k - i][-m:]
            x.append(np.linalg.solve(a, rhs))
        g = np.array([im.symmetric(edge.s @ v) for v in x])
        bd = shifted.Response(self.j, 40.0, edge.release, g)
        old = shifted.Response(self.j, 40.0, edge.release, g[:-2])
        grid = np.linspace(0, shifted.LIMIT, 41)
        _, beta, _ = bd.react(grid)
        error = np.max(abs(old.react(grid)[1] / beta - 1))
        if not (error < 1e-7 and np.all(beta > 0)):
            raise ArithmeticError("unreliable condensed response")
        return bd, dict(
            dimension=len(a) + self.dimension,
            norm_margin=ma,
            energy_margin=mb,
            moment_flux_change=error,
        )


def eliminate(j, base):
    """Taylor coefficients of Aoo - Aoc Acc⁻¹ Aco about the shifted energy."""
    n, h, w, e, _ = base
    m = len(w) * (3 + j)
    if len(n) <= m:
        raise ValueError("missing internal functions")

    def check(a):
        triangular = cholesky(a[m:, m:], lower=True)
        x = solve_triangular(triangular, a[m:, :m], lower=True)
        return im.symmetric(a[:m, :m] - x.T @ x)

    mass = check(n)
    positive = check(h + (35 - 2 * e[0]) * n)
    energy = 2 * e[0] + shifted.ENERGY
    a = h[:, :m] - energy * n[:, :m]
    solve, _ = precision._factor(h[m:, m:], n[m:, m:], energy)
    x = solve(a[m:])
    terms = [a[:m] - a[m:].T @ x]
    v = shifted.STEP * (n[m:, :m] - n[m:, m:] @ x)
    terms.append(-shifted.STEP * (n[:m, :m] - n[:m, m:] @ x) + x.T @ v)
    for _ in range(3):
        y = solve(v)
        terms.append(-v.T @ y)
        v = shifted.STEP * (n[m:, m:] @ y)
        terms.append(-y.T @ v)
    return Interior(
        j, w, e, len(n) - m, (mass, positive), np.array([im.symmetric(q) for q in terms])
    )
