"""Check both words in products and reordered nuclear collision pencils."""

import os
import shutil
from decimal import Decimal, localcontext

import numpy as np
import pytest
from threadpoolctl import threadpool_limits

from cf import paired_math as pm

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="paired matrix operations require a C++17 compiler",
)


def _exact(hi, lo):
    return Decimal.from_float(float(hi)) + Decimal.from_float(float(lo))


def _pair(rng, m, n):
    # Supply column-strided inputs, including values on several binary scales.
    a = np.ldexp(rng.normal(size=(m, 2 * n)), rng.integers(-11, 12, size=(m, 2 * n)))
    da = np.spacing(a) * rng.uniform(-0.49, 0.49, size=a.shape)
    return a[:, ::2], da[:, ::2]


@pytest.mark.parametrize(
    "shape", [(8, 17, 9), (39, 161, 4), (41, 159, 3), (40, 160, 4), (197, 161, 7)]
)
def test_dot_decimal_reference_across_tiles_and_dispatch(shape):
    m, k, n = shape
    rng = np.random.default_rng(7192 + k)
    a, da = _pair(rng, m, k)
    b, db = _pair(rng, k, n)
    a[-1, :] = da[-1, :] = 0
    # The high-word product vanishes at (0,0), the two low inputs give a
    # nonzero result. This comparison would fail for ordinary BLAS products.
    a[0, :] = da[0, :] = 0.0
    a[0, :2] = [1.0, -1.0]
    da[0, 0] = 2.0**-55
    b[:2, 0] = [1.0, 1.0]
    db[:2, 0] = [2.0**-57, 2.0**-58]
    with threadpool_limits(limits=1):
        c, dc = pm.dot((a, da), (b, db), jobs=2)
    assert c.shape == dc.shape == (m, n)
    assert c[0, 0] == pytest.approx(9 * 2.0**-58, rel=1e-13, abs=0)
    assert np.all(c[-1, :] == 0) and np.all(dc[-1, :] == 0)
    assert np.any(dc)
    with localcontext() as context:
        context.prec = 80
        # Test the first and last rows, both sides of each tile boundary
        # and columns of the complete short dimension.
        sample = {0, 1, m // 2, m - 2, m - 1}
        sample.update(i for i in (95, 96, 191, 192) if i < m)
        for i in sample:
            row = [_exact(x, y) for x, y in zip(a[i], da[i], strict=True)]
            for j in range(n):
                terms = [x * _exact(u, v) for x, u, v in zip(row, b[:, j], db[:, j], strict=True)]
                mag = sum(map(abs, terms))
                assert abs(_exact(c[i, j], dc[i, j]) - sum(terms)) <= Decimal("5e-27") * mag


@pytest.mark.parametrize("energy", [None, (-4.44821092312371, -(2.0**-54)), (2.0, 2.0**-55)])
def test_pencil_matches_decimal_norm_and_shifted_hamiltonian(energy):
    rng = np.random.default_rng(6612)
    a = rng.normal(size=(13, 13, 4))
    a += a.swapaxes(0, 1)
    a[:, :, 2:] *= np.spacing(a[:, :, :2]) * 0.0625
    if energy is not None and energy[0] == 2.0:
        # Force complete cancellation of the leading Hamiltonian.
        a[:, :, 1] = 2 * a[:, :, 0]
    ids = np.array([12, 4, 11, 8, 3, 9, 2, 6, 1, 0])[::2]
    h, dh = pm.pencil(a, ids, energy, 2)
    assert h.shape == dh.shape == (len(ids), len(ids))
    np.testing.assert_array_equal(h, h.T)
    np.testing.assert_array_equal(dh, dh.T)
    with localcontext() as context:
        context.prec = 80
        for i, u in enumerate(ids):
            for j, v in enumerate(ids):
                norm = _exact(a[u, v, 0], a[u, v, 2])
                want = norm
                if energy is not None:
                    want = _exact(a[u, v, 1], a[u, v, 3]) - _exact(*energy) * norm
                assert abs(want - _exact(h[i, j], dh[i, j])) < Decimal("3e-30")


def test_dimension_and_index_guards():
    a = np.ones((3, 3, 4))
    for selection, jobs in [([], 1), ([3], 1), ([-1, 0], 1), ([0], 0), ([[0, 1]], 1)]:
        with pytest.raises(ValueError):
            pm.pencil(a, selection, None, jobs)
    x = np.eye(3)
    for bad in ((x, x.T[:2]), (x[:2], x[:2])):
        with pytest.raises(ValueError):
            pm.dot((x, x), bad)
    with pytest.raises(ValueError):
        pm.dot((x, x), (x, x), jobs=0)
