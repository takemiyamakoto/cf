"""Physical-space and high-precision checks of the restricted interactions."""

from itertools import combinations

import numpy as np
import pytest
from scipy.special import roots_legendre

from cf import coupled_nn, interior_integrals, intrinsic, solid
from cf import pionless as nn
from cf.restricted_overlap import scalar_overlap
from cf.weak_reference import quadratic_forms

# Distinct 3+1 partitions. The last particle of the permuted ket is
# particle 2 in the bra's zero-based numbering, versus particle 3 in the bra.
PERM = (2, 0, 3, 1)
JAC = nn.jacobi(4)
ROT = JAC[:, PERM] @ JAC.T
A = np.array([[1.2, 0.23, 0], [0.23, 0.64, 0], [0, 0, 0.28]])
B = np.array([[0.7, -0.13, 0], [-0.13, 1.1, 0], [0, 0, 0.24]])
BR = ROT.T @ B @ ROT
RADIUS = 2.4
U = np.array([0, 0, 2 / np.sqrt(3)])
V = ROT.T @ U
CUTS = dict(bra=(U, RADIUS), ket=(V, RADIUS))
S = ("three", 0, 0, 0)
PAIRS = list(combinations(range(4), 2))


def _axis(pair):
    i, j = pair
    return JAC[:, i] - JAC[:, j]


def _probe(left, nodes=24):
    return interior_integrals.probe(
        left,
        (B, S, []),
        0,
        coupled_nn.calibrate(),
        RADIUS,
        permutation=solid.PERMS.index(PERM),
        nq=nodes,
    )


def _spectator_potentials(order):
    """Integrate 1/r and the two central potentials in physical distance.

    The spectator distance is 3/4 of d = |Y-Z| for the two cluster
    separations Y,Z. With x=|Y| and y=|Z| the relative-angle Jacobian
    is d/(xy). Splitting the square at x=y makes the lower limit of d
    linear and cancels the Coulomb singularity analytically.
    """
    m = A + BR
    uv = np.array([U, V])
    c = uv @ np.linalg.solve(m, uv.T)
    g = np.linalg.inv(c)
    scale = (np.linalg.det(m) * np.linalg.det(c)) ** -1.5 / np.pi
    nodes, weights = roots_legendre(order)
    nodes = (1 + nodes) / 2
    w = weights / 2
    x = RADIUS * nodes[:, None, None]
    y = x * nodes[None, :, None]
    d = x - y + 2 * y * nodes[None, None, :]
    coeff = RADIUS * x * (2 * y) * w[:, None, None] * w[None, :, None] * w[None, None, :]

    # Contributions from both triangles at the same physical distance.
    def weight(r, t):
        return np.exp(
            -0.5 * (g[0, 0] * r * r + g[1, 1] * t * t + g[0, 1] * (r * r + t * t - d * d))
        )

    volume = scale * coeff * x * y * (weight(x, y) + weight(y, x))
    fit = coupled_nn.calibrate()
    return [
        nn.COULOMB * np.sum(volume) / 0.75,
        nn.INTERACTION[2] * np.sum(volume * d * np.exp(-nn.INTERACTION[5] * (0.75 * d) ** 2 / 2)),
        fit.central * np.sum(volume * d * np.exp(-((fit.central_cutoff * 0.75 * d / 2) ** 2))),
    ]


def test_spectator_coulomb_and_central_against_distance_quadrature():
    pair = PAIRS.index((2, 3))
    np.testing.assert_allclose(_axis((2, 3)), 0.75 * (U - V), rtol=1e-14, atol=1e-15)
    ref = _spectator_potentials(28)
    np.testing.assert_allclose(_spectator_potentials(16), ref, rtol=2e-13, atol=0)
    values = _probe((A, S, []), nodes=64)
    got = values[6 * (np.array([13, 1, 7]) + pair)]
    np.testing.assert_allclose(got, ref, rtol=1e-10, atol=0)


def test_central_and_three_body_graphs_with_updated_precisions():
    values = _probe((A, S, []))
    fit = coupled_nn.calibrate()

    # Add the Gaussian regulators before any integration. This avoids the
    # rank-one covariance update and the production cut-moment recurrence.
    def shifted(*pairs, strength):
        vectors = np.array([_axis(p) for p in pairs])
        return float(scalar_overlap(A + strength * vectors.T @ vectors, BR, **CUTS, digits=32))

    for i, pair in enumerate(PAIRS):
        central = nn.INTERACTION[2] * shifted(pair, strength=nn.INTERACTION[5])
        triplet = fit.central * shifted(pair, strength=fit.central_cutoff**2 / 2)
        np.testing.assert_allclose(
            [values[6 * (1 + i)], values[6 * (7 + i)]], [central, triplet], rtol=1e-11, atol=0
        )
    for i, triplet in enumerate(combinations(range(4), 3)):
        # Choose each of the three particles once as the common endpoint.
        spatial = 0
        for center in triplet:
            p, q = [tuple(sorted((center, k))) for k in triplet if k != center]
            spatial += shifted(p, q, strength=nn.INTERACTION[7])
        assert values[6 * (19 + i)] == pytest.approx(
            intrinsic.THREE_BODY * spatial, rel=1e-11, abs=0
        )


def test_tensor_graph_against_two_harmonic_derivative():
    # An internal D wave on the bra and the interaction's own H₂ supply
    # the two vertices. The regulator must change the cut geometry too.
    axis = np.array([1.0, 0.0, 0.0])
    values = _probe((A, ("three", 1, 2, 0), [axis]))
    fit = coupled_nn.calibrate()
    for pair in ((0, 1), (0, 3)):
        d = _axis(pair)
        a = A + (fit.cutoff**2 / 2) * np.outer(d, d)
        moment, _ = quadratic_forms(a, BR, axis, d, **CUTS, digits=23)
        reference = fit.strength * float(moment)
        assert abs(reference) > 1e-8
        assert values[138 + 22 * PAIRS.index(pair)] == pytest.approx(reference, rel=1e-10, abs=0)
