"""Nested additions to the 7-scale deuteron and 5×5 trimer bases."""

import numpy as np

from . import continuum, coupled_nn, intrinsic
from .tensor_basis import Basis

# Lengths on the mass-scaled Jacobi coordinates in fm. The order defines the scan.
EXTRA_D = (0.45, 10.7, 1.80)
EXTRA_T = ((0.47, 1.70), (1.45, 6.20), (4.50, 2.20))


def _trimer_basis(k, charge):
    """Append individual diagonal width pairs to each angular sector."""
    base = intrinsic._trimer_basis(5, charge, intrinsic.COMPACT_T[5])
    extra = [intrinsic._trimer_basis(1, charge, ([b], [c])) for b, c in EXTRA_T[:k]]

    def join(blocks):
        return Basis(
            np.concatenate([v.a for v in blocks]),
            np.concatenate([v.labels for v in blocks]),
            np.concatenate([v.axis for v in blocks]),
            None,
            blocks[0].spin,
        )

    return tuple(join(blocks) for blocks in zip(base, *extra, strict=True))


def extension(k, jobs=1):
    """Return the fixed force, ground states and all intrinsic pseudostates at step k."""
    if not isinstance(k, (int, np.integer)) or not 0 <= k <= len(EXTRA_D):
        raise ValueError("expected extension index 0 through 3")
    if not isinstance(jobs, (int, np.integer)) or jobs < 1:
        raise ValueError("expected a positive job count")
    fit = coupled_nn.calibrate()
    b = np.array(intrinsic.COMPACT_D[7] + EXTRA_D[:k])
    d = intrinsic.deuteron(fit, len(b), widths=b)
    levels = [continuum._solve(d, *intrinsic._deuteron_matrices(fit, b))]
    states = [d]
    for charge in (0, 1):
        s, u = _trimer_basis(k, charge)
        n, h = intrinsic._trimer_matrices(fit, charge, intrinsic.THREE_BODY, jobs, s, u)
        state = intrinsic._solve(
            intrinsic._component(s, charge, 0),
            intrinsic._component(u, charge, 2),
            n,
            h,
            intrinsic.TOL,
        )
        states.append(state)
        levels.append(continuum._solve(state, n, h))
    if any(len(st.vector) != st.rank for st in states):
        raise ArithmeticError("intrinsic extension lost a metric direction")
    return fit, tuple(states), tuple(levels)
