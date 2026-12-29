"""Test overlap witnesses, including when only the low words decide the sign."""

import os
import shutil

import mpmath
import numpy as np
import pytest

from cf import paired_basis, paired_witness

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None,
    reason="two-word products require a C++17 compiler",
)


@pytest.mark.parametrize("sign", [-1, 1])
def test_rounded_singular_does_not_decide_sign(sign):
    hi = np.ones((2, 2))
    lo = np.zeros((2, 2))
    lo[1, 1] = sign * 2.0**-60
    assert np.array_equal(hi + lo, hi)
    row, v = paired_witness.witness((hi, lo))
    np.testing.assert_array_equal(v, [-1.0, 1.0])
    assert row["failed_pivot"] == 2
    assert row["quadratic_hi"] == lo[1, 1]
    assert row["quadratic_lo"] == 0
    assert row["negative"] == (sign < 0)
    assert row["rayleigh"] == sign * 2.0**-61


def test_assembly_order_and_trial_evaluated_in_original_basis(monkeypatch):
    monkeypatch.setattr(paired_basis, "widths", lambda: [0.1])
    monkeypatch.setattr(paired_basis, "NINNER", 2)
    # 5 open, 2 × 3 closed, then 2 × 4 compact. Select one compact block.
    n = 19
    ids = np.r_[11:15, 5:11]
    rng = np.random.default_rng(83)
    u = rng.normal(size=(n, n))
    hi = np.eye(n) + u.T @ u / n
    lo = np.spacing(hi) * 0.22
    p = ids[7]
    # Give an interior vector an exactly duplicated high row and column.
    # Subtract enough from the diagonal to force a reproducible failure.
    hi[p] = hi[ids[0]]
    hi[:, p] = hi[:, ids[0]]
    hi[p, p] -= 2.0**-36
    matrix = np.stack((hi, -hi, lo, -lo), axis=-1)
    row, v = paired_witness.inspect(matrix, j=2, closed=2, compact=1, stored=2)
    assert row["open_dimension"] == 5
    assert row["interior_dimension"] == len(ids)
    assert row["negative"] and row["failed_pivot"] == 8
    assert v[p] == 1
    assert np.all(v[np.setdiff1d(np.arange(n), ids[:8])] == 0)
    mp = mpmath.mp.clone()
    mp.dps = 70
    y = mp.matrix(v.tolist())
    exact = (y.T * (mp.matrix(hi.tolist()) + mp.matrix(lo.tolist())) * y)[0]
    reported = mp.mpf(row["quadratic_hi"]) + row["quadratic_lo"]
    assert abs(reported - exact) < mp.mpf("1e-29")
    assert row["rayleigh"] == pytest.approx(float(exact / (y.T * y)[0]), rel=1e-13, abs=0)


def test_first_pivot_and_no_failed_pivot():
    a = np.diag([-1.0, 2.0])
    zero = np.zeros_like(a)
    row, v = paired_witness.witness((a, zero))
    assert row["failed_pivot"] == 1 and row["rayleigh"] == -1
    np.testing.assert_array_equal(v, [1.0, 0.0])
    with pytest.raises(ArithmeticError, match="no failed"):
        paired_witness.witness((np.eye(2), zero))
    with pytest.raises(ValueError):
        paired_witness.quadratic((a, zero), [1.0])
    with pytest.raises(ValueError):
        paired_witness.quadratic((a, zero), [1.0, np.nan])
    with pytest.raises(ValueError):
        paired_witness.witness((a, zero[:1]))
