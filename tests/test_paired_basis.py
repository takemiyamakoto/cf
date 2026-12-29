"""Independent spatial, intrinsic-coordinate and blocked assembly checks."""

import os
import shutil
from decimal import Decimal, localcontext
from itertools import combinations_with_replacement
from types import SimpleNamespace

import mpmath
import numpy as np
import pytest

from cf import (
    cluster_ladder,
    continuum,
    intrinsic,
    paired_basis,
    product_basis,
    spinor_study,
    spinors,
)
from cf import pionless as nn

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="paired kernels require C++17"
)
FIT = SimpleNamespace(cutoff=1.35, central_cutoff=1.29, central=-62.2, strength=-2.0)
decimal = np.frompyfunc(lambda x: Decimal.from_float(float(x)), 1, 1)


def _words(a, k):
    return decimal(a[..., k]) + decimal(a[..., k + 2])


def _level():
    """Use real primitive axes but synthetic complete nonorthogonal spectra."""
    rng = np.random.default_rng(6718)
    states = []
    spectra = []
    corrections = []
    for original, (ns, nd) in zip(cluster_ladder.shapes(3), ((1, 1), (2, 1), (2, 2)), strict=True):
        rank = ns + nd
        # The largest ground dual entry is deliberately away from index zero.
        c = np.roll(np.eye(rank) + 0.12 * rng.normal(size=(rank, rank)), 1, axis=0)
        lo = np.spacing(c) * rng.uniform(-0.48, 0.48, size=c.shape)

        def component(v, idx):
            count = len(idx)
            return intrinsic.Component(
                v.widths[:count], v.labels[:count], v.axis[:count], c[idx, 0]
            )

        s = component(original.s, np.arange(ns))
        d = component(original.d, ns + np.arange(nd))
        states.append(intrinsic.State(-1.0, s, d, 0.1, rank, 0.0))
        spectra.append(continuum.Spectrum(np.arange(-1, rank - 1.0), c, 0.0, 0.0))
        corrections.append((np.zeros(rank), lo))
    return (FIT, states, spectra), corrections


@pytest.mark.parametrize("mode", ["paired", "grouped"])
def test_scalar_norm_and_kinetic_at_full_precision(monkeypatch, mode):
    def weights(j, keys, reduce):
        # Select the identity permutation and the scalar overlap/kinetic term.
        w = np.zeros((len(keys), len(keys), 24, 270))
        mask = np.zeros((len(keys), len(keys), 24), np.int32)
        w[:, :, 0, 0] = 1.0
        mask[:, :, 0] = 1
        return w, mask

    monkeypatch.setattr(spinors, "_coefficients", weights)
    a = np.array([[1.2, 0.16, -0.24], [0.16, 1.13, -0.06], [-0.24, -0.06, 0.94]])
    b = np.array([[0.2, 0.1, 0.12], [0.1, 0.6, -0.1], [0.12, -0.1, 1.2]])
    rows = [(x, ("c", 0, 0, i), []) for i, x in enumerate((a, b, b))]
    _, data = spinors.elements(rows, 0, FIT, 2, wide=mode)
    mp = mpmath.mp.clone()
    mp.dps = 70
    for i, (u, _, _) in enumerate(rows):
        for j, (v, _, _) in enumerate(rows[: i + 1]):
            x, y = mp.matrix(u.tolist()), mp.matrix(v.tolist())
            norm = mp.det(x + y) ** mp.mpf("-1.5")

            # Differentiate free Gaussian evolution instead of reusing the
            # trace formula in the native kernel.
            def heat(t):
                p = mp.eye(3) + 2 * t * y
                return (mp.det(p) * mp.det(x + y * p**-1)) ** mp.mpf("-1.5")

            kinetic = -mp.mpf(nn.KIN) * mp.diff(heat, mp.zero)
            for k, ref in enumerate((norm, kinetic)):
                hi, lo = data[i, j, k], data[i, j, k + 2]
                assert lo != 0.0
                assert abs((mp.mpf(float(hi)) + mp.mpf(float(lo))) / ref - 1) < mp.mpf("2e-29")


@pytest.mark.parametrize("j,start", [(0, 0), (2, 4)])
def test_grouped_kernel_interleaved_spin_and_charge_products(j, start):
    level, _ = _level()
    rows = list(spinors.channel_rows(j, level[1], [0.1]))
    rows += list(spinors.compact_rows(j, 2, 0))
    # Nonconsecutive repeated spatial rows force both a split group and
    # placements in the opposite triangle of the original ordering.
    rows += [rows[4]] * 10
    scale, grouped = spinors.elements(rows, j, FIT, 2, start=start, wide="grouped")
    sc, paired = spinors.elements(rows, j, FIT, 1, start=start, wide="paired")
    np.testing.assert_array_equal(scale, sc)
    assert np.all(grouped[:start] == 0)
    assert np.all(grouped[np.triu_indices(len(rows), 1)] == 0)
    # A grouping can reverse bra and ket. Their permuted Gaussian input
    # rotations are rounded separately before the two-word spatial evaluation.
    np.testing.assert_allclose(grouped[:, :, :2], paired[:, :, :2], rtol=3e-12, atol=3e-12)
    assert np.count_nonzero(grouped[:, :, 2:]) > len(rows)
    for mode in ("paired", "grouped"):
        # In this order both kernels use the same bra and ket for every pair.
        adjacent = sorted(
            rows, key=lambda r: (r[1][0], tuple(r[0].flat), tuple(np.asarray(r[2]).flat))
        )
        _, data = spinors.elements(adjacent, j, FIT, 1, wide=mode)
        with localcontext() as ctx:
            ctx.prec = 70
            if mode == "paired":
                ref = [_words(data, k) for k in (0, 1)]
            else:
                for k in (0, 1):
                    assert np.max(abs(_words(data, k) - ref[k])) < Decimal("2e-24")


def _full_products(spec, lo, dd):
    """Form and invert the entire product matrix, including every excited pair."""
    mp = mpmath.mp.clone()
    mp.dps = 65
    n = len(spec.coeff)
    c = mp.matrix(
        [
            [mp.mpf(float(spec.coeff[i, j])) + mp.mpf(float(lo[i, j])) for j in range(n)]
            for i in range(n)
        ]
    )
    if dd:
        pairs = list(combinations_with_replacement(range(n), 2))
        y = mp.matrix(len(pairs))
        for col, (a, b) in enumerate(pairs):
            for row, (i, j) in enumerate(pairs):
                value = c[i, a] * c[j, b] + c[j, a] * c[i, b]
                y[row, col] = mp.sqrt(3 if a == b else 6) * value / (2 if i == j else 1)
    else:
        y = 2 * c
    dual = y**-1
    pivot = max(range(y.rows), key=lambda i: abs(dual[0, i]))
    # Remove the ground contribution by reconstructing all other coordinates.
    excited = y[:, 1:] * dual[1:, :]
    basis = np.array(
        [[Decimal(str(y[i, 0])) for i in range(y.rows)]]
        + [
            [Decimal(str(excited[i, j])) for i in range(y.rows)]
            for j in range(y.cols)
            if j != pivot
        ]
    )
    return basis, np.array([Decimal(str(dual[0, i])) for i in range(y.rows)])


def _basis(spec, lo, dd, w, k, ell):
    full, dual = _full_products(spec, lo[1], dd)
    d = len(full)
    # Use the same physical radial coordinates. Separately check that the
    # supplied rotation whitens the independently evaluated Gaussian norm.
    radial = product_basis.rotation(k, ell)
    r = decimal(radial[..., 0]) + decimal(radial[..., 1])
    widths = spinor_study.radial_widths()[:k]
    gram = (2 / (np.sqrt(widths[:, None] / widths) + np.sqrt(widths / widths[:, None]))) ** (
        1.5 + ell
    )
    rr = np.array(r, float)
    np.testing.assert_allclose(rr @ gram @ rr.T, np.eye(k), atol=2e-12, rtol=0)
    x = np.zeros((w + k * (d - 1), w * d), dtype=object)
    x[:w] = np.kron(np.eye(w, dtype=int).astype(object), full[:1])
    x[w:, : k * d] = np.kron(r, full[1:])
    return x, full, dual


def _entries(rng, shape):
    hi = rng.normal(size=(*shape, 2))
    lo = np.spacing(hi) * rng.uniform(-0.45, 0.45, size=hi.shape)
    return np.concatenate((hi, lo), axis=2)


@pytest.mark.parametrize("index,ell", [(0, 0), (1, 0), (2, 2)])
def test_one_sided_transform_explicit_all_state_products(index, ell):
    # Width-major rows, a 12-column native tile plus a partially filled tile.
    rng = np.random.default_rng(221 + index)
    (_, _, spectra), low = _level()
    spec = spectra[index]
    dd = index == 0
    with localcontext() as ctx:
        ctx.prec = 70
        x, full, dual = _basis(spec, low[index], dd, 4, 3, ell)
        g, p = product_basis.vectors(spec, low[index][1], dd)
        for pair, ref in ((g, full[0]), (p, dual)):
            assert np.max(abs(decimal(pair[:, 0]) + decimal(pair[:, 1]) - ref)) < Decimal("2e-28")
        raw = _entries(rng, (29, x.shape[1])).transpose(1, 0, 2)
        scale = rng.uniform(0.4, 1.8, size=len(raw))
        got = product_basis.transform(raw, scale, spec, low[index], 3, ell, dd, 2)
        for k in (0, 1):
            ref = (x * decimal(scale)) @ _words(raw, k)
            assert np.max(abs(_words(got, k) - ref)) < Decimal("2e-26")


@pytest.mark.parametrize("j,compact", [(0, 0), (2, 2)])
def test_block_gather_and_full_contraction(tmp_path, monkeypatch, j, compact):
    level, low = _level()
    _, states, spectra = level
    rng = np.random.default_rng(818 + j)
    widths = spinor_study.radial_widths()[:3]
    monkeypatch.setattr(paired_basis, "widths", lambda: widths.copy())
    rows = [*spinors.channel_rows(j, states, widths), *spinors.compact_rows(j, compact, 0)]
    # Shuffle the stored matrix and poison every unused entry of its upper
    # triangle. Store partitions that cut through physical channel blocks.
    n = len(rows)
    perm = rng.permutation(n)
    scale = rng.uniform(0.2, 1.7, size=n)
    raw = _entries(rng, (n, n))
    upper = np.triu_indices(n, 1)
    raw[upper] = raw.transpose(1, 0, 2)[upper]
    stored = raw[np.ix_(perm, perm)]
    stored[upper] = np.nan
    steps = [(0, 1), (1, 9), (9, n - 3), (n - 3, n)]
    files = []
    for first, last in steps:
        files.append(tmp_path / f"{first}.npy")
        np.save(files[-1], stored[first:last, :last])
    storage = paired_basis.load([rows[p] for p in perm], steps, files, scale[perm])
    inv = np.argsort(perm)
    u, v = np.array([n - 1, 0, 3, 1, 1]), np.array([2, 1, n - 2, 0])
    np.testing.assert_array_equal(storage.get(inv[u], inv[v], 2), raw[np.ix_(u, v)])
    k = 2
    result, dims = paired_basis.assemble(j, level, low, storage, 2, k, compact)
    np.testing.assert_array_equal(result, result.transpose(1, 0, 2))
    # Construct one dense congruence in original primitive order. The open
    # rows precede each complete closed width, then the compact functions.
    w = len(widths)
    with localcontext() as ctx:
        ctx.prec = 70
        blocks = [
            _basis(spectra[c], low[c], c == 0, w, k, j if c else 0)[0]
            for c in [0, 1, 2] + [1, 2] * (j // 2)
        ]
        np.testing.assert_array_equal(dims, [(len(b) - w) // k for b in blocks])
        entries = []
        for i in range(k + 1):
            offset = 0
            for block in blocks:
                if i == 0:
                    part = block[:w]
                else:
                    part = np.split(block[w:], k)[i - 1]
                entries.extend(np.pad(part, ((0, 0), (offset, n - offset - block.shape[1]))))
                offset += block.shape[1]
        entries.extend(np.eye(n, dtype=int).astype(object)[offset:])
        x = np.asarray(entries, dtype=object) * decimal(scale)
        for idx in (0, 1):
            ref = (x @ _words(raw, idx)) @ x.T
            assert np.max(abs(_words(result, idx) - ref)) < Decimal("3e-25")
