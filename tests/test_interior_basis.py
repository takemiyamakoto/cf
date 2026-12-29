"""Tests for elimination after the restricted primitive integral assembly."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.special import gamma

from cf import continuum, shifted
from cf import four_body as fb
from cf import interior_basis as ib


@pytest.fixture(scope="module", params=[0, 2])
def example(request):
    b = ib.make(request.param, 1 / np.square([1.0, 3.0, 7.0]), nd=3, nt=2, compact=2)
    random = np.random.default_rng(300 + request.param)
    m = random.normal(size=(len(b.rows), len(b.rows)))
    n = np.eye(len(m))
    h = 5 * n + (m + m.T) * 0.02
    a = ib.contract(b, n, h, 8.0)
    return b, n, h, a


def test_complete_products_and_boundary(example):
    b, n, h, a = example
    assert tuple(x.rank for x in b.states) == (6, 16, 16)
    np.testing.assert_allclose(b.release, [3.91458112, 3.17201669], atol=1e-7)
    # Build an independent change of basis using the older sparse expansion.
    x = np.zeros_like(n)
    for i, row in enumerate(b.rows[: a.compact_start]):
        ch, k = divmod(row[3], len(b.widths))
        x[i, a.blocks[ch][k, 0]] = row[4]
    start = a.compact_start
    x[start:, start:] = np.eye(len(n) - start)
    columns, meta = continuum.contraction(b.j, b.spectra, b.widths, (5, 15))
    for i, info in enumerate(meta):
        ch = {"dd": 0, "pt": 1, "nh": 2}[info["partition"]]
        if ch:
            ch += 2 * info["spin"]
            level = info["right"]
        else:
            # The symmetric pair ordering uses the upper triangle by row.
            level = list(zip(*np.triu_indices(6), strict=True)).index((info["left"], info["right"]))
        index = a.blocks[ch][info["width_index"], level]
        x[:start, index] = columns[:, i].toarray().ravel()
    np.testing.assert_allclose(a.norm[0], x.T @ n @ x, rtol=2e-13, atol=1.0e-11)
    expected = x.T @ h @ x
    for i, ch in enumerate(b.channels):
        ell = b.j if ch else 0
        p = ell + 1.5
        g = (
            np.sqrt(2 * b.widths**p / gamma(p))
            * a.radius ** (ell + 1)
            * np.exp(-b.widths * a.radius**2 / 2)
        )
        np.testing.assert_allclose(a.edge[0][a.blocks[i][:, 0], i], g, rtol=1e-14)
        # Spherical reduction applies even for the closed channel products.
        for ids in a.blocks[i].T:
            expected[np.ix_(ids, ids)] += fb.KAPPA[ch] / a.radius * np.outer(g, g)
    np.testing.assert_allclose(a.ham[0], expected, rtol=2e-12, atol=1.0e-10)


def test_full_inverse_matches_explicit_schur(example):
    b, _, _, a = example
    options = dict(opened=[2, 0], closed=[1], compact=1)
    result, diag = ib.response(a, **options)
    assert diag["accepted"], diag
    assert result.radius == 8.0
    assert diag["endpoint_relative"] < 1e-11
    assert diag["moment_flux_change"] < 1e-10
    n, h, edge = (pair[0] for pair in ib._select(a, **options))
    q = 2 * len(b.channels)
    assert diag["dimension"] == q + 20 + (2 + b.j) * 16
    assert not np.any(edge[q:])
    for energy in (0.0, shifted.ENERGY, shifted.LIMIT):
        p = h - (2 * b.states[0].energy + energy) * n
        schur = p[:q, :q] - p[:q, q:] @ np.linalg.solve(p[q:, q:], p[q:, :q])
        direct = edge[:q].T @ np.linalg.solve(schur, edge[:q])
        np.testing.assert_allclose(
            np.linalg.inv(result.derivative(energy)), direct, atol=1.0e-12, rtol=1.0e-10
        )


def test_failed_basis_rejected_without_dropping_states(example):
    _, _, _, a = example
    neg = tuple(-m for m in a.norm)
    bad = replace(a, norm=neg)
    r, diag = ib.response(bad, closed=0, compact=0)
    assert r is None and diag["norm_failure"] and not diag["accepted"]
    bad = replace(a, ham=tuple(-100 * m for m in a.norm))
    r, diag = ib.response(bad, closed=0, compact=0)
    assert r is None and diag["energy_failure"]
    for kw in (
        dict(opened=[]),
        dict(closed=[2, 2]),
        dict(compact=3),
        dict(opened=[0, 3]),
        dict(jobs=0),
    ):
        with pytest.raises(ValueError):
            ib.response(a, **kw)


def test_primitive_preconditions_and_low_words(example):
    b, n, h, a = example
    low = n * 1.0e-18
    changed = ib.contract(b, (n, low), h, a.radius)
    # The compact block uses identity coordinates with no radial conversion.
    assert changed.norm[1][-1, -1] == 1.0e-18
    for bad in (n[:1], n + np.nan, np.tril(h), h.astype(complex)):
        with pytest.raises(ValueError):
            ib.contract(b, bad, h, a.radius)
    with pytest.raises(ValueError):
        ib.make(0, [1.0, 1.0])
    with pytest.raises(ValueError):
        ib.make(1, [1.0])


def test_nested_deletions_before_contraction():
    b = ib.make(2, [0.6], nd=6, nt=3, compact=1)
    # Encoding raw primitive indices in a symmetric input makes it possible
    # to check every selected coefficient, spin label, axis and exponent.
    values = np.arange(len(b.rows), dtype=float)
    table = np.diag(values)
    for chain in (
        [dict(nd=n) for n in range(3, 7)],
        [dict(pairs=n) for n in range(4, 10)],
        [dict(nd=5, nt=2), dict(nd=5, nt=3)],
    ):
        previous = set()
        energies = np.zeros(3)
        for kw in chain:
            s, n, h = ib.subset(b, table, (table, table * 1.0e-18), **kw)
            ix = np.diag(n[0]).astype(int)
            assert previous < set(ix)
            previous = set(ix)
            expected = np.array([x.energy for x in s.states])
            assert np.all(expected <= energies + 1e-12)
            energies = expected
            assert min(s.release) > 0.0
            nd = kw.get("nd", 6)
            pairs = kw.get("pairs", kw.get("nt", 3) ** 2)
            assert tuple(x.rank for x in s.states) == (2 * nd, 4 * pairs, 4 * pairs)
            expected_rows = nd * (2 * nd + 1) + 4 * 4 * pairs + 4
            assert len(s.rows) == len(ix) == expected_rows
            np.testing.assert_array_equal(h[1], table[np.ix_(ix, ix)] * 1.0e-18)
            for row, i in zip(s.rows, ix, strict=True):
                source = b.rows[i]
                assert row[1] == source[1]
                np.testing.assert_array_equal(row[0], source[0])
                np.testing.assert_array_equal(row[2], source[2])
    for kw in (dict(nd=7), dict(nt=4), dict(nt=2, pairs=4), dict(pairs=0)):
        with pytest.raises(ValueError):
            ib.subset(b, table, table, **kw)


def test_partial_contraction_is_bitwise_identical(example):
    b, n, h, a = example
    for stored, query in (([2, 0], [0, 2]), ([1], [1]), ([], [])):
        selected = ib.contract(b, n, h, a.radius, closed_ids=stored)
        assert selected.norm[0].shape[0] < len(b.rows)
        op = [1, 2, 0]
        baseline = ib._select(a, op, query, 1)
        partial = ib._select(selected, op, query, 1)
        for original, retained in zip(baseline, partial, strict=True):
            np.testing.assert_array_equal(original, retained)
        with pytest.raises(ValueError, match="omitted"):
            ib.response(selected, closed=[min(set(op) - set(stored))])


def test_rotation_slabs_preserve_both_words(example):
    b, _, h, _ = example
    rotations = [ib._transform(b, ch) for ch in b.channels]
    blocks, first = ib._blocks(rotations, 3, np.array([0, 2]))
    matrix = (h, h * 3e-17)
    whole = ib._rotate(matrix, rotations, blocks, first, 1, tile=len(h))
    slabs = ib._rotate(matrix, rotations, blocks, first, 1, tile=17)
    np.testing.assert_array_equal(whole, slabs)
