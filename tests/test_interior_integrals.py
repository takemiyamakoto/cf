"""Check unrestricted recovery and the full permutation sum in both sectors."""

import numpy as np
import pytest

from cf import interior_basis, interior_integrals, restricted_overlap, spinors


def examples(j):
    b = interior_basis.make(j, [1 / 9, 1 / 324], nd=3, nt=2, compact=3)
    # One row per spin/charge/angular identity, including compact functions.
    rows = {r[1]: r for r in b.rows}
    return b.fit, list(rows.values())


@pytest.mark.parametrize("j", [0, 2])
def test_whole_space_recovery(j):
    fit, rows = examples(j)
    assert set(len(r[2]) for r in rows) == {0, 1, 2}
    scale, full = spinors.elements(rows, j, fit, jobs=1, wide="grouped")
    raw = interior_integrals.elements(rows, j, fit, None)
    for i, (hi, lo) in enumerate(raw):
        reference = np.outer(scale, scale) * (full[:, :, i] + full[:, :, i + 2])
        np.testing.assert_allclose(np.tril(hi + lo), reference, rtol=3e-10, atol=2e-11)
        np.testing.assert_array_equal(hi, hi.T)
        np.testing.assert_array_equal(lo, lo.T)


@pytest.mark.parametrize("j", [0, 2])
def test_group_reduction_reciprocity_and_positive_norm(j):
    fit, rows = examples(j)
    direct = interior_integrals.elements(rows, j, fit, 13, nq=32)
    reverse = interior_integrals.elements(rows[::-1], j, fit, 13, nq=32, reduce=False, jobs=2)
    for (hi, _), (other, _) in zip(direct, reverse, strict=True):
        np.testing.assert_allclose(hi, other[::-1, ::-1], rtol=3e-10, atol=5e-11)
    assert np.linalg.eigvalsh(direct[0][0])[0] > -1.0e-13


def test_normalized_scalar_entries_with_both_cuts():
    b = interior_basis.make(0, [1 / 324], nd=4, nt=2)
    dd, tri = (
        min((r for r in b.rows if r[1] == key), key=lambda r: np.linalg.det(r[0]))
        for key in (("dd", 0, 0), ("three", 1, 0, 0))
    )
    rows = [dd, tri]
    (norm, _), _ = interior_integrals.elements(rows, 0, b.fit, 7)
    for i, a in enumerate(rows):
        for j, q in enumerate(rows):
            ref = restricted_overlap.channel_overlap(a, q, 7, 7)
            scale = (64 * np.linalg.det(a[0]) * np.linalg.det(q[0])) ** 0.75
            assert norm[i, j] == pytest.approx(float(ref) * scale, rel=1e-10, abs=2e-14)


def test_input_validation():
    fit, rows = examples(0)
    for s in (np.nan, 0, -1):
        with pytest.raises(ValueError):
            interior_integrals.elements(rows, 0, fit, s)
    for q in (4, 7.5, 300):
        with pytest.raises(ValueError):
            interior_integrals.elements(rows, 0, fit, 20, nq=q)
    with pytest.raises(ValueError):
        interior_integrals.probe(rows[0], rows[1], 0, fit, 20, permutation=24)


def test_tiled_normalization_retains_both_words_exactly():
    from cf import cluster_ladder

    rng = np.random.default_rng(301)
    n = 27
    values = rng.standard_normal((n, n, 4))
    values[:, :, 2:] *= 1e-16
    scale = rng.lognormal(size=n)
    factor = cluster_ladder._product((scale[:, None], 0.0), (scale[None, :], 0.0))
    small = interior_integrals._normalize(values, scale, block=5)
    for k, item in enumerate(small):
        full = cluster_ladder._product((values[:, :, k], values[:, :, k + 2]), factor)
        for actual, reference in zip(item, full, strict=True):
            np.testing.assert_array_equal(actual, np.tril(reference) + np.tril(reference, -1).T)
    values[-1, 2, 1] = np.nan
    with pytest.raises(ArithmeticError, match="nonfinite"):
        interior_integrals._normalize(values, scale, block=5)
