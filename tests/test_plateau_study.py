"""Checks for the enlarged restricted basis and its open-channel coordinates."""

from dataclasses import replace
from types import SimpleNamespace

import mpmath
import numpy as np
import pytest

from cf import free_join, paired_basis, shifted, tail_accuracy
from cf import interior_basis as ib
from cf import plateau_study as ps


def _split(x):
    hi = np.asarray(x, dtype=float)
    return hi, np.asarray(x - hi, dtype=float)


@pytest.mark.parametrize("ell", [0, 2])
def test_plateau_radial_gram_and_surface(ell):
    # Direct free reduced-wave integrals with the same hard cut and all
    # twenty production exponents. Compare against an untransformed solve.
    mp = mpmath.mp.clone()
    mp.dps = 70
    w = [mp.mpf(float(x)) for x in ps.widths()]
    r = mp.mpf(40)
    moments = [
        [
            [v * r ** (n + 1) for n, v in enumerate(free_join._moments(mp, (a + b) * r**2 / 2))]
            for b in w[: i + 1]
        ]
        for i, a in enumerate(w)
    ]
    mass, kinetic, _, surface = free_join._forms(mp, w, r, ell, moments)
    expected_condition = float(mp.cond(mp.matrix(mass.tolist())))
    g = mp.matrix(surface.tolist())
    exact = float(mp.fdot(g, mp.lu_solve(mp.matrix(kinetic.tolist()), g)))
    norm, ham, edge = map(_split, (mass, kinetic, surface[:, None]))
    info = ib._orthogonalize_open(norm, ham, edge, len(w), 1)
    assert info["open_condition_inf"] == pytest.approx(expected_condition, rel=1e-12)
    assert expected_condition > 1e14
    assert 0 < info["open_pivot"] < 1e-10
    error = np.max(abs((norm[0] - np.eye(len(w))) + norm[1]))
    assert error == info["open_identity_error"]
    assert error < 1e-15
    actual = edge[0].T @ np.linalg.solve(ham[0], edge[0])
    assert actual.item() == pytest.approx(exact, rel=2e-12)


def test_singular_high_word_recovers_all_channels_and_couplings():
    # Manufacture two different open blocks. In each the high words
    # alone have rank one, but we know the exact inverse change of basis.
    mp = mpmath.mp.clone()
    mp.dps = 60
    t = mp.eye(6)
    for i, power in ((1, 30), (3, 29)):
        t[i, i - 1] = 1
        t[i, i] = mp.mpf(2) ** -power
    # The two remaining coordinates represent closed and compact states.
    n = mp.eye(6)
    for i in range(6):
        for j in range(i):
            if i // 2 != j // 2 or i == 5:
                n[i, j] = n[j, i] = mp.mpf(i + j) / 128
    h = n * 3 + mp.eye(6)
    h[2, 1] = h[1, 2] = mp.mpf(1) / 64
    h[5, 5] = 9
    e = mp.matrix([[1, 0], [-2, 0], [0, 3], [0, 1], [0, 0], [0, 0]])

    def split(x):
        return _split(np.array(x.tolist(), dtype=object))

    norm, ham, edge = map(split, (t * n * t.T, t * h * t.T, t * e))
    assert np.linalg.matrix_rank(norm[0]) == 4
    assert norm[1][1, 1] == 2.0**-60
    info = ib._orthogonalize_open(norm, ham, edge, 2, 1)
    assert info["open_condition_inf"] > 1e18
    assert info["open_pivot"] == pytest.approx(2.0**-60, abs=0, rel=1e-14)
    for pair, expected in zip((norm, ham, edge), (n, h, e), strict=True):
        np.testing.assert_allclose(
            pair[0] + pair[1], np.array(expected.tolist(), float), rtol=1e-13, atol=1e-14
        )
    # A genuinely missing or negative direction must never be discarded.
    for sign in (0, -1):
        bad = split(t * n * t.T)
        bad[1][1, 1] *= sign
        with pytest.raises(ArithmeticError, match="nonpositive open overlap"):
            ib._orthogonalize_open(bad, ham, edge, 2, 1)


@pytest.mark.parametrize("j", [0, 2])
def test_response_preserves_closed_sector_and_shared_contraction(j):
    b = ib.make(j, 1 / np.square([1.0, 3.0, 7.0]), nd=3, nt=2, compact=2)
    rng = np.random.default_rng(500 + j)
    m = rng.normal(size=(len(b.rows), len(b.rows)))
    norm = np.eye(len(m)) + 0.001 * (m + m.T)
    ham = 5 * norm + 0.02 * (m + m.T)
    a = ib.contract(b, norm, ham, 8.0, closed_ids=[1, 2])
    selected = dict(opened=[2, 0], closed=[1], compact=1)
    before = ib._select(a, **selected)
    plain, plain_info = ib.response(a, **selected)
    rotated, info = ib.response(a, orthogonal_open=True, **selected)
    assert plain_info["accepted"] and info["accepted"]
    assert info["dimension"] == plain_info["dimension"] == len(before[0][0])
    assert info["open_identity_error"] < 1e-20
    bad = replace(a, norm=tuple(-v for v in a.norm))
    rejected, failure = ib.response(bad, orthogonal_open=True, **selected)
    assert rejected is None and not failure["accepted"]
    assert failure["status"] == "nonpositive open overlap"
    # Every selection shares the same parent contraction, so it must
    # survive a solve byte for byte, including the residual arrays.
    for original, actual in zip(before, ib._select(a, **selected), strict=True):
        np.testing.assert_array_equal(original, actual)
    n, h, e = (x[0] for x in before)
    k = 2 * len(b.channels)
    np.testing.assert_array_equal(e[k:], 0)
    for energy in (0.0, shifted.ENERGY, shifted.LIMIT):
        p = h - (2 * b.states[0].energy + energy) * n
        coupling = p[:k, k:] @ np.linalg.solve(p[k:, k:], p[k:, :k])
        assert np.linalg.norm(coupling) > 0
        boundary = e[:k].T @ np.linalg.solve(p[:k, :k] - coupling, e[:k])
        np.testing.assert_allclose(
            np.linalg.inv(rotated.derivative(energy)), boundary, rtol=1e-9, atol=1e-13
        )
        np.testing.assert_allclose(
            rotated.react(energy)[1], plain.react(energy)[1], rtol=1e-10, atol=0
        )


def test_independent_nested_sweeps():
    cases, sequence = ps.schedule()
    primary = ps.Case()
    assert cases["primary"] == primary
    assert len(cases) == 23
    assert len(sequence) == 29
    assert set(cases) == {x["case"] for x in sequence}
    for tag, key, sizes in (
        ("join", "radius", range(40, 45)),
        ("deuteron", "nd", range(9, 13)),
        ("trimers", "pairs", range(13, 17)),
        ("open", "opened", range(17, 21)),
        ("compact", "compact", (96, 128, 160, 192)),
        ("closed", "closed", range(6, 10)),
    ):
        rows = [x for x in sequence if x["series"] == tag]
        assert [x["size"] for x in rows] == list(sizes)
        assert sum(x["case"] == "primary" for x in rows) == 1
        for row in rows:
            expected = replace(primary, **{key: row["size"]})
            assert cases[row["case"]] == expected
            assert expected.name == row["case"]
    combined = [x for x in sequence if x["series"] == "combined"]
    assert [x["size"] for x in combined] == [1, 2, 3, 4]
    for i, row in enumerate(combined):
        assert cases[row["case"]] == ps.Case(
            nd=9 + i, pairs=13 + i, opened=17 + i, compact=96 + 32 * i, closed=6 + i
        )
    assert primary.radial_count == len(ps.widths()) == 20
    np.testing.assert_array_equal(ps.widths()[:15], paired_basis.widths()[:15])
    np.testing.assert_allclose(1 / np.sqrt(ps.widths()[15:]), [14.1, 16.6, 20, 27, 42])
    prev = set(range(20)) - {1, 4, 9}
    for size, add in zip(range(17, 21), (None, 4, 9, 1), strict=True):
        if add is not None:
            prev.add(add)
        assert ps.Case(opened=size).open_ids == sorted(prev)
    assert primary.open_ids == list(range(20))


def test_actual_intrinsic_grids_are_nested():
    b = ps.basis(0)
    lengths = tail_accuracy.grids()["production12"]
    np.testing.assert_allclose(
        b.states[0].s.widths[:, 0, 0], 1 / np.square(lengths), rtol=1e-14, atol=0
    )
    np.testing.assert_array_equal(b.widths, ps.widths())
    assert b.compact == 192
    for series in ([(d, 16) for d in range(9, 13)], [(12, p) for p in range(13, 17)]):
        previous = set()
        energy = np.zeros(3)
        for d, p in series:
            small, ids = ib._subspace(b, d, None, 1, pairs=p)
            assert previous < set(ids)
            assert len(ids) == len(set(ids)) == 20 * (d * (2 * d + 1) + 8 * p) + 384
            previous = set(ids)
            values = np.array([state.energy for state in small.states])
            assert np.all(values <= energy + 1e-12)
            energy = values


@pytest.mark.parametrize("values", [[1, 2], [1, 1, 2], [0, 2, 3], [1, np.inf, 2], [[1, 2, 3]]])
def test_invalid_production_lengths(values):
    with pytest.raises(ValueError, match="length"):
        ib.make(0, [0.5], nd=3, d_lengths=values)


def test_cannot_reuse_rotation_for_different_problems():
    for key in ("radius", "nodes", "pairs", "nd"):
        other = replace(ps.Case(), **{key: getattr(ps.Case(), key) - 1})
        with pytest.raises(ValueError, match="shared"):
            ps.solve_group(None, None, [ps.Case(), other], 1)


def test_group_keeps_all_closed_widths_and_requests_orthogonalization(monkeypatch):
    # Check the actual group selectors through the response call without
    # allocating a four-body matrix. Keep the largest trial in the middle.
    trials = [ps.Case(closed=k, opened=17, nd=11) for k in [6, 9, 7, 8]]
    calls = []
    marker = object()

    def contract(b, n, h, radius, *, jobs, closed_ids):
        calls.append(closed_ids)
        return marker

    def response(a, *, opened, closed, compact, jobs, orthogonal_open):
        assert a is marker and orthogonal_open
        assert opened == trials[0].open_ids
        assert compact == 192
        calls.append(closed)
        return None, {"status": "test rejection"}

    monkeypatch.setattr(ib, "subset", lambda b, n, h, **kw: (b, n, h))
    monkeypatch.setattr(ib, "contract", contract)
    monkeypatch.setattr(ib, "response", response)
    with pytest.raises(ArithmeticError, match="test rejection"):
        ps.solve_group(SimpleNamespace(j=0), (None, None), trials, 1)
    assert calls == [list(range(9)), [0, 2, 4, 5, 6, 8]]
