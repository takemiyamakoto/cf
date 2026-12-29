"""Independent checks on scan intersections, physical dimensions and prefix order."""

from collections import defaultdict

import numpy as np
import pytest

from cf import continuum_study as cs
from cf import expanded as ex


def test_inventory():
    cases, seq = cs.schedule()
    assert len(cases) == len(set(cases.values())) == 44
    assert cases["primary"] == cs.Basis(1600, 7, 5, 13, 99, 6)
    assert [cases["primary"].dimension(j) for j in (0, 2)] == [5129, 9595]
    groups = defaultdict(list)
    for row in seq:
        groups[row["series"]].append((row["size"], row["case"]))
    assert len(groups) == 8
    assert all(len(v) >= 4 and v == sorted(v) for v in groups.values())
    assert groups["intrinsic"][-1] == (7, groups["compact"][0][1])
    intersection = "compact_control448"
    assert sum(r["case"] == intersection for r in seq) == 5
    assert {r["case"] for r in seq} == set(cases)
    assert groups["excitations"][0][0] == 0
    assert groups["closed_widths"][-1] == (10, intersection)
    assert groups["matching_radius"][1] == (24, intersection)
    assert groups["open_widths"][0] == (15, intersection)
    assert groups["compact"][-1][1] == "primary"


@pytest.mark.parametrize("j", [0, 2])
def test_sections(monkeypatch, j):
    monkeypatch.setattr(cs, "COMPACT", (2, 3, 5))
    monkeypatch.setattr(cs, "FULL", (1, 4, 5))
    monkeypatch.setattr(cs, "ANCHOR", 3)
    monkeypatch.setattr(cs, "TIERS", (0, 1, 2))
    monkeypatch.setattr(cs, "WIDTHS", (1, 2))
    m = 3 + j
    q = m * 2 + 6 + (j + 2) * 5
    n = np.arange(q * q, dtype=float).reshape(q, q)
    s = np.arange(q * m).reshape(m, q)
    p = ex.Pencil(
        3 * n, n, s, np.ones(2), j, 2, 1, np.array([1, 1, 1, 1, 2, 2]), np.array([0, 1, 0, 1, 0, 1])
    )
    scans = dict(
        compact=cs.FULL, compact_control=cs.COMPACT, closed_widths=cs.WIDTHS, excitations=cs.TIERS
    )
    for name, values in scans.items():
        h, y, edge, stops = cs.sections(p, name)
        for stop, k in zip(stops, values, strict=True):
            args = (
                k if name.startswith("compact") else 3,
                k if name == "excitations" else 2,
                k if name == "closed_widths" else 2,
            )
            hh, yy, f = p.select(*args)
            # Column labels in the fixture allow an independent reordering check.
            o = np.argsort(edge[0, :stop])
            np.testing.assert_array_equal(y[np.ix_(o, o)], yy)
            np.testing.assert_array_equal(h[np.ix_(o, o)], hh)
            np.testing.assert_array_equal(edge[:, o], f)
    y = cs.subset(p, 4, 1)
    assert len(y.tiers) == 3 and not y.radial.any()
    for a, b in zip(y.select(3, 1, 1), p.select(3, 1, 1), strict=True):
        np.testing.assert_array_equal(a, b)
    with pytest.raises(ValueError):
        cs.sections(p, "unknown")


def test_metric_rejects_invalid_gram_and_deep_modes():
    n = np.diag([1.0, 1.0e-9, 0.3])
    h = np.diag([-34.0, 1.0, 2.0])
    checks = cs.metric(h, n)
    assert checks["norm_rcond"] == pytest.approx(1.0e-9)
    with pytest.raises(ArithmeticError, match="overlap"):
        cs.metric(h, n - np.diag([0, 1, 0]))
    with pytest.raises(ArithmeticError, match="level"):
        cs.metric(h * 2, n)
    with pytest.raises(ValueError):
        cs.generate("unused", 0)


def test_extension_order_matches_labeled_dense_fixture():
    j = 0
    # Six ground Gaussians, two closed products, four compact functions.
    rng = np.random.default_rng(572)
    a = rng.normal(size=(18, 18))
    n = a + a.T
    base = (n[:12, :12], -n[:12, :12], np.array([1.0, 2.0]), np.arange(3), [1, 2])
    ext = dict(n=n[12:], h=-n[12:], w=np.array([3.0, 4.0]))
    cases = list(ex.insert(j, base, ext, 1))
    for (y, h, w, *_), ix in zip(
        cases,
        (
            [0, 1, 2, 3, 4, 5, 6, 7, 8, 9],
            [0, 1, 12, 2, 3, 14, 4, 5, 16, 6, 7, 8, 9],
            [0, 1, 12, 13, 2, 3, 14, 15, 4, 5, 16, 17, 6, 7, 8, 9],
        ),
        strict=True,
    ):
        np.testing.assert_array_equal(y, n[np.ix_(ix, ix)])
        np.testing.assert_array_equal(-h, y)
        np.testing.assert_array_equal(w, np.arange(1, len(w) + 1))
