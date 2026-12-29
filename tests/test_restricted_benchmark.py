"""Check the radial projection against scalar overlaps and the archived sweep."""

import csv
from pathlib import Path

import numpy as np
import pytest

from cf import paired_basis, restricted_overlap
from cf import restricted_benchmark as rb

DATA = Path(__file__).resolve().parents[1] / "results/restricted/expanded/scattering"


def _read(name):
    with (DATA / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def blocks():
    return rb._primitives()


def test_exchange_kernels_at_unequal_lengths(blocks):
    """Validate both matrix legs separately before forming T^t K T."""
    n = len(paired_basis.widths())
    for bra, ket in rb.PAIRS:
        left, right = blocks[bra], blocks[ket]
        direct, exchange = rb._kernels(left, right)
        assert direct.shape == exchange.shape == (n, n)
        if bra != ket:
            np.testing.assert_array_equal(direct, np.zeros_like(direct))
        for i, j in ((n - 1, 7), (13, n - 3)):
            a, b = left[i], right[j]
            scale = (64 * np.linalg.det(a[0]) * np.linalg.det(b[0])) ** 0.75
            df, xf = restricted_overlap.channel_blocks(a, b, None, None)
            np.testing.assert_allclose(
                [direct[i, j], exchange[i, j]],
                [float(df * scale), float(xf * scale)],
                rtol=1.0e-12,
                atol=1.0e-15,
            )


def test_projected_overlaps_and_reference_data():
    ref = _read("restricted.csv")
    actual = rb.compare(ref)
    archive = _read("projection.csv")
    assert len(actual) == len(archive) == 12 * len(rb.RANKS)
    for i, (r, a) in enumerate(zip(actual, archive, strict=True)):
        source = ref[i // len(rb.RANKS)]
        assert r.keys() == a.keys()
        for key in ("bra", "ket"):
            assert r[key] == a[key] == source[key]
        for key in ("split_fm", "length_fm", "rank"):
            assert r[key] == float(a[key])
        assert r["rank"] == rb.RANKS[i % len(rb.RANKS)]
        for key in (
            "exact_direct",
            "full_exchange",
            "exact_exchange",
            "projected_exchange",
            "both_cut",
            "projected",
            "error",
            "abs_error",
        ):
            assert r[key] == pytest.approx(float(a[key]), rel=2.0e-10, abs=5.0e-11)
        assert r["both_cut"] == float(source["both_cut"])
        assert r["relative_error"] == abs(r["error"]) / r["both_cut"]
        assert r["projected"] == r["exact_direct"] + r["projected_exchange"]
        if r["rank"] == 0:
            assert r["projected"] == pytest.approx(float(source["direct_only_cut"]), rel=1.0e-12)
            assert r["error"] == pytest.approx(float(source["exchange_removed"]), abs=3.0e-15)
    assert max(x["relative_error"] for x in actual if x["rank"] == 18) < 0.0011


def test_perturbed_direct_is_rejected(monkeypatch, blocks):
    monkeypatch.setattr(rb, "_primitives", lambda: blocks)
    row = _read("restricted.csv")[0]
    with pytest.raises(ArithmeticError, match="normalization"):
        rb.compare([dict(row, direct_only_cut=0.0)])
    with pytest.raises(ValueError, match="length"):
        rb.compare([dict(row, length_fm=42.0)])
