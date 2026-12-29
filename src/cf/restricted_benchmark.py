"""Compare the projected exchange overlap with exact scalar two-radius integrals."""

import numpy as np
from scipy.special import gammainc

from . import cluster_ladder, paired_basis, solid, spinors
from . import pionless as nn
from .restricted_match import transform

RANKS = (0, 1, 2, 3, 4, 5, 6, 18)
PAIRS = (("dd", "dd"), ("dd", "three"), ("three", "three"))


def _primitives():
    """Same diffuse intrinsic rows as restricted_overlap.examples at each width."""
    states = cluster_ladder.shapes(9)
    blocks = {"dd": [], "three": []}
    for w in paired_basis.widths():
        candidates = [r for r in spinors.channel_rows(0, states, [w]) if not r[2]]
        for key in (("dd", 0, 0), ("three", 1, 0, 0)):
            matching = (r for r in candidates if r[1] == key)
            blocks[key[0]].append(min(matching, key=lambda r: np.linalg.det(r[0])))
    return blocks


def _kernels(left, right):
    """Full-space direct and exchange matrices including Gaussian scales."""
    a = np.array([r[0] for r in left])
    b = np.array([r[0] for r in right])
    keys = tuple(dict.fromkeys([left[0][1], right[0][1]]))
    weights = solid.weights(0, keys, reduce=False)[0, -1, :, 0]
    rotations = nn.permutations_and_weights(4)[0].copy()
    rotations[0] = np.eye(3)
    ket = rotations.transpose(0, 2, 1)[:, None] @ b @ rotations[:, None]
    norm = np.linalg.det(a[None, :, None] + ket[:, None]) ** -1.5
    norm *= (64 * np.linalg.det(a)[:, None] * np.linalg.det(b)) ** 0.75
    # The unpermuted channel joins the same center-of-mass partition.
    # Pair interchange also preserves the D-D separation up to its sign.
    same = left[0][1][0] == right[0][1][0]
    dd = left[0][1][0] == "dd"
    direct = np.array(
        [same and (sorted(p[:2]) in ([0, 1], [2, 3]) if dd else p[3] == 3) for p in solid.PERMS]
    )
    return tuple(np.einsum("p,pij->ij", weights[mask], norm[mask]) for mask in (direct, ~direct))


def compare(rows):
    """Return one row per scalar benchmark and exchange projection rank.

    Each reference has the same radial length on both sides and the same join.
    Only exchange is transformed. The direct contribution is always the exact
    single-radius restriction. Relative errors use the total restricted overlap.
    """
    widths = paired_basis.widths()
    blocks = _primitives()
    matrices = {(a, b): _kernels(blocks[a], blocks[b]) for a, b in PAIRS}
    maps = {}
    results = []
    for r in rows:
        length, split = float(r["length_fm"]), float(r["split_fm"])
        pair = (r["bra"], r["ket"])
        if pair not in matrices or not all(np.isfinite(t) and t > 0 for t in (length, split)):
            raise ValueError("unknown scalar benchmark geometry")
        ids = np.flatnonzero(np.isclose(widths * length * length, 1.0, atol=0, rtol=1.0e-14))
        if len(ids) != 1:
            raise ValueError("unknown benchmark length")
        index = ids.item()
        direct, kernel = matrices[pair]
        full_exchange = kernel[index, index]
        exact_direct = direct[index, index] * gammainc(1.5, split**2 * widths[index])
        target = float(r["both_cut"])
        # Test against the separately summed 24-permutation reference before
        # projecting. The direct-only comparison isolates the cut convention.
        expected = [float(r["full"]), float(r["direct_only_cut"]), float(r["exchange_removed"])]
        evaluated = [
            direct[index, index] + full_exchange,
            exact_direct + full_exchange,
            exact_direct + full_exchange - target,
        ]
        if not target > 0 or not np.allclose(evaluated, expected, rtol=1.0e-12, atol=2.0e-15):
            raise ArithmeticError("inconsistent scalar benchmark normalization")
        for rank in RANKS:
            if (split, rank) not in maps:
                hi, _ = transform(0, split, rank)
                if hi.shape != kernel.shape or not np.isfinite(hi).all():
                    raise ArithmeticError("invalid radial exchange map")
                maps[split, rank] = hi
            t = maps[split, rank]
            exchange = (t.T @ kernel @ t)[index, index]
            projected = exact_direct + exchange
            error = projected - target
            results.append(
                dict(
                    length_fm=length,
                    split_fm=split,
                    bra=pair[0],
                    ket=pair[1],
                    rank=rank,
                    exact_direct=exact_direct,
                    full_exchange=full_exchange,
                    exact_exchange=target - exact_direct,
                    projected_exchange=exchange,
                    both_cut=target,
                    projected=projected,
                    error=error,
                    abs_error=abs(error),
                    relative_error=abs(error / target),
                )
            )
    return results
