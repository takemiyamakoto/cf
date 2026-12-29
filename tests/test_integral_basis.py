"""Check blockwise contractions with independently reordered primitive matrices."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from cf import continuum, expanded, intrinsic, spinor_study, spinors
from cf import integral_basis as ib

ARCHIVE = Path(__file__).resolve().parents[1] / "results/resolved/intrinsic"


def level(count=None):
    """Real 4/2 primitive shapes with synthetic, non-diagonal excitation coefficients."""
    rng = np.random.default_rng(771)
    states, spectra = [], []
    for name in ("d_4", "t_2", "h_2"):
        g = intrinsic.load(ARCHIVE / f"compact_{name}.npz")
        if count is not None:

            def part(c):
                return intrinsic.Component(
                    c.widths[:count], c.labels[:count], c.axis[:count], rng.normal(size=count)
                )

            g = replace(g, s=part(g.s), d=part(g.d), rank=2 * count)
        energies = np.r_[g.energy, np.arange(1, g.rank, dtype=float)]
        v = np.column_stack([g.vector, rng.normal(size=(g.rank, g.rank - 1))])
        states.append(g)
        spectra.append(continuum.Spectrum(energies, v, 0.0, 0.0))
    return None, states, spectra


def sample(size, seed):
    rng = np.random.default_rng(seed)
    scale = rng.uniform(0.2, 1.9, size)
    x = rng.normal(size=(size, size, 3))
    return scale, x + x.transpose(1, 0, 2)


def lower(a):
    return np.moveaxis(np.tril(np.moveaxis(a, -1, 0)), 0, -1)


def reference(j, states, spec, w, scale, full, radii=expanded.RADII):
    """Contract once in the old product-major order, then group by the width list."""
    counts = tuple(len(c.energies) - 1 for c in spec[:2])
    n, h, info = expanded.contract(
        j, states, spec, w, lower(full), scale, counts=counts, radii=radii
    )
    # Sort only the closed columns, preserving every open and compact index.
    closed = [i for k in radii for i, c in enumerate(info) if c["width_index"] == k]
    m = (3 + j) * len(w)
    perm = np.r_[0:m, m + np.array(closed), m + len(info) : len(n)]
    ix = np.ix_(perm, perm)
    return n[ix], h[ix], w, np.array([c.energy for c in states]), [info[i] for i in closed]


def compare(actual, expected):
    assert actual[4] == expected[4]
    for i in (2, 3):
        np.testing.assert_array_equal(actual[i], expected[i])
    for i in (0, 1):
        np.testing.assert_array_equal(actual[i], actual[i].T)
        # The sparse and dense sums have different reduction order.
        np.testing.assert_allclose(actual[i], expected[i], rtol=3e-12, atol=3e-11)


@pytest.mark.parametrize("j,compact", [(0, 0), (2, 2)])
def test_blocks_and_scales(j, compact):
    _, states, spec = level()
    w = np.array([0.09, 0.7, 0.2])
    radii = (2, 0)
    rows = list(spinors.channel_rows(j, states, w))
    p = len(rows)
    scale, full = sample(p + compact * (2 + j), 144 + j)
    basis = ib.mapping(j, states, spec, scale, w, radii)
    n, h, _, _, meta = reference(j, states, spec, w, scale, full, radii)
    assert basis.metadata == meta and basis.raw == p
    for channel, expected in enumerate((n, h)):
        got = basis.apply(full[:, :, channel], scale)
        np.testing.assert_allclose(got, expected, rtol=3e-12, atol=3e-11)
    # One-sided application includes each channel scale. Compact rows are
    # scaled only when the full two-sided transformation is applied.
    y = np.random.default_rng(27).normal(size=(p, 4))
    ground = np.zeros((p, (3 + j) * len(w)))
    ground[np.arange(p), [row[3] for row in rows]] = scale[:p] * [row[4] for row in rows]
    np.testing.assert_allclose(basis.left(y)[: ground.shape[1]], ground.T @ y, atol=1e-12)
    with pytest.raises(ValueError):
        basis.left(y[:-1])
    with pytest.raises(ValueError):
        basis.apply(full[:, :, 0], scale[:-1])


def key(row):
    # The variational weights and target columns can change at the next level.
    a, label, axes, *_ = row
    return tuple(a.flat), label, tuple(np.asarray(axes).flat)


@pytest.mark.parametrize("j", [0, 2])
def test_nested_permutations_and_new_open_products(j, monkeypatch):
    levels = [level(1), level(2)]
    size = 2
    w = spinor_study.radial_widths()
    rows, indices = ib.union(j, levels, size)
    assert np.any(np.diff(indices[-1]) < 0)
    with pytest.raises(ValueError):
        ib.union(j, levels[::-1], size)
    extra = np.array([0.071, 0.041])
    new = list(spinors.channel_rows(j, levels[-1][1], extra))
    by_key = {key(row): i for i, row in enumerate(rows + new)}
    assert len(by_key) == len(rows) + len(new)
    scale, full = sample(len(by_key), 881 + j)

    def locations(items):
        return np.array([by_key[key(row)] for row in items])

    def mock(items, sector, fit, jobs, *, start, wide):
        # Make every incorrectly dispatched dd×dd entry conspicuous. Include
        # both previously computed and newly interleaved dd products.
        assert sector == j
        ix = locations(items)
        a = lower(full[np.ix_(ix, ix)])
        if wide == "mixed":
            dd = [i for i, r in enumerate(items) if r[1][0] == "dd"]
            a[np.ix_(dd, dd)] += 101.0
        else:
            assert wide is True
        a[:start] = 0.0
        return scale[ix], a

    monkeypatch.setattr(spinors, "elements", mock)
    s, raw = ib.hybrid(j, None, rows, 1)
    np.testing.assert_array_equal(raw, lower(full[: len(rows), : len(rows)]))
    compact = list(spinors.compact_rows(j, size, (3 + j) * len(w)))
    for (_, states, spec), indices_at_level in zip(levels, indices, strict=True):
        ix = locations([*spinors.channel_rows(j, states, w), *compact])
        np.testing.assert_array_equal(indices_at_level, ix)
        base = ib.assemble(j, states, spec, s, raw, indices=indices_at_level)
        compare(base, reference(j, states, spec, w, scale[ix], full[np.ix_(ix, ix)]))

    # Extending the open widths must agree with full recomputation. In
    # particular the pre-existing closed/compact products keep their order.
    _, states, spec = levels[-1]
    all_w = np.r_[w, extra]
    ix = locations([*spinors.channel_rows(j, states, all_w), *compact])
    ref = reference(j, states, spec, all_w, scale[ix], full[np.ix_(ix, ix)])
    for wide in (False, True):
        actual = ib.extend_open(j, levels[-1], size, base, extra, 1, all_wide=wide)
        compare(actual, ref)
