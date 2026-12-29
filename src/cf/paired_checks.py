"""Independent endpoint solves and microscopic-boundary diagnostics."""

from dataclasses import replace

import numpy as np

from . import cluster_ladder as cl
from . import paired_basis, paired_match, paired_math, paired_reduction, shifted


def endpoints(u, matrix, jobs, closed=9, compact=448, *, cut=paired_match.cut):
    """Re-factorize at 0 and 100 eV. Compare with the interior moment series."""
    j = u.j
    ids = paired_reduction.subset(j, len(matrix), closed, compact)
    if len(ids) != u.dimension:
        raise ValueError("wrong microscopic basis")
    m = (j + 3) * len(paired_basis.widths())
    data = []
    for energy in (0.0, shifted.LIMIT):
        total = cl._sum((2 * u.energies[0], 2 * u.energy_low[0]), (energy, 0.0))
        a = paired_math.pencil(matrix, ids, total, jobs)
        direct, _, solve, diag = paired_reduction.schur(a, m, False, jobs)
        del a, solve
        constant = replace(u, coefficients=[direct, tuple(np.zeros_like(x) for x in direct)])
        for split, count in ((26, 15), (32, 16), (35, 16)):

            def run(src, center):
                trial = cut(src, split, center=center)
                selected = paired_match.select(j, trial, range(count), range(count))
                if src is constant:
                    # Fixed-energy solve has no Taylor slope, including in the tail.
                    selected[0][3].fill(0.0)
                return paired_match.solve(j, split, selected)[0]

            response = run(u, shifted.ENERGY)
            ref = run(constant, energy)
            d = ref.derivative(energy)
            err = np.max(abs(response.derivative(energy) - d)) / np.max(abs(d))
            flux = np.max(abs(response.react(energy)[1] / ref.react(energy)[1] - 1))
            if not max(err, flux) < 1.0e-7:
                raise ArithmeticError(f"inconsistent direct endpoint {energy} {split} {err} {flux}")
            data.append(
                dict(
                    J=j,
                    energy_ev=energy * 1.0e6,
                    split_fm=split,
                    opened=count,
                    derivative_relative=err,
                    max_current_relative=flux,
                    **diag,
                )
            )
    return data
