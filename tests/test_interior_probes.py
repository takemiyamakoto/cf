"""Check direct and permuted nuclear integrals before spin summation."""

import numpy as np
import pytest

from cf import coupled_nn, interior_integrals, solid
from cf import pionless as nn
from cf.weak_reference import quadratic_forms, scalar_forms


@pytest.mark.parametrize("permutation", [(0, 1, 2, 3), (2, 0, 3, 1)])
@pytest.mark.parametrize("j", [0, 2])
def test_weak_probe_against_independent_spatial_integral(j, permutation):
    # 3+1 Jacobi channel. J=2 adds a relative D wave on both rows.
    a = np.diag([1.2, 0.55, 0.23])
    b = np.diag([0.7, 1.15, 0.28])
    p = np.array([0.0, 0.0, 1.0])
    key = ("three", 0, 0, 0)
    left = (a, key, [p] if j else [])
    right = (b, key, [p] if j else [])
    i = solid.PERMS.index(permutation)
    s = 2.4
    actual = interior_integrals.probe(left, right, j, coupled_nn.calibrate(), s, permutation=i)
    t = np.eye(3) if not i else nn.permutations_and_weights(4)[0][i]
    q = t.T @ p
    b = t.T @ b @ t
    bra, ket = (p * 2 / np.sqrt(3), s), (q * 2 / np.sqrt(3), s)
    if j:
        n, k = quadratic_forms(a, b, p, q, bra, ket, digits=23)
    else:
        n, k = scalar_forms(a, b, bra, ket, digits=30)
    np.testing.assert_allclose(
        [actual[270], actual[0] / nn.KIN], [float(n), float(k)], rtol=1e-10, atol=1e-14
    )
