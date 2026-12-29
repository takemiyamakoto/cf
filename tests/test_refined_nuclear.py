"""Tests for the forward extension of the direct four-body calculation."""

from dataclasses import replace
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
import pytest

from cf import coupled, interior_basis, plateau_study, spinors
from cf import refined_nuclear as rn

BASE = Path(__file__).resolve().parents[1] / rn.BASELINE


def test_updated_levels_reuse_only_identical_cases():
    old, _ = plateau_study.schedule()
    cases, series = rn.schedule()
    assert len(cases) == 23 and len(series) == 29
    assert set(cases) == {x["case"] for x in series}
    assert {cases[k] for k in cases.keys() - old.keys()} == {rn.DEUTERON, rn.COMPACT, rn.LARGEST}
    assert all(old[k] == cases[k] for k in old.keys() & cases.keys())
    assert {old[k] for k in old.keys() - cases.keys()} == {
        replace(rn.PRIMARY, nd=9),
        replace(rn.PRIMARY, compact=96),
        replace(rn.PRIMARY, nd=9, compact=96, pairs=13, opened=17, closed=6),
    }

    def levels(tag):
        return [x["size"] for x in series if x["series"] == tag]

    assert levels("deuteron") == [10, 11, 12, 13]
    assert levels("compact") == [128, 160, 192, 224]
    assert levels("join") == [40, 41, 42, 43, 44]
    combined = [cases[r["case"]] for r in series if r["series"] == "combined"]
    assert [(t.nd, t.pairs, t.opened, t.closed, t.compact) for t in combined] == [
        (10, 14, 18, 7, 128),
        (11, 15, 19, 8, 160),
        (12, 16, 20, 9, 192),
        (13, 16, 20, 9, 224),
    ]


@pytest.mark.parametrize("j", [0, 2])
def test_original_lengths_and_compact_prefix_embedded_before_contraction(j, tmp_path):
    widths = plateau_study.widths()[:2]
    b = interior_basis.make(j, widths, nd=13, nt=4, compact=2, d_lengths=rn.lengths())
    n = len(b.rows)
    # Tag the endpoints of each primitive pair with their original row indices.
    tags = np.arange(n**2).reshape(n, n)
    small, ((selected,),) = rn._parent(b, ((tags,),), 1)
    assert b.states[0].rank == 26 and small.states[0].rank == 24
    assert b.states[0].energy < small.states[0].energy
    np.testing.assert_array_equal(rn.lengths()[:-1], rn.tail_accuracy.grids()["production12"])
    assert rn.lengths()[-1] == 0.15
    order = list(combinations_with_replacement(range(26), 2))
    pairs = list(combinations_with_replacement([*range(12), *range(13, 25)], 2))
    ids = [i * len(order) + order.index(p) for i in range(2) for p in pairs]
    ids.extend(range(2 * len(order), n))
    np.testing.assert_array_equal(selected, tags[np.ix_(ids, ids)])
    path = tmp_path / "primitive.npy"
    raw = np.lib.format.open_memmap(path, mode="w+", shape=(2, 2, n, n), dtype=float)
    for k in range(4):
        raw[k // 2, k % 2] = tags + k
    del raw
    _, mapped = rn._parent(b, path, 1)
    for k in range(4):
        np.testing.assert_array_equal(mapped[k // 2][k % 2], selected + k)
    # Both the spatial correlations and the angular directions must be nested.
    larger = spinors.compact_rows(j, 224, 20 * (j + 3))
    for row in spinors.compact_rows(j, 192, 20 * (j + 3)):
        other = next(larger)
        np.testing.assert_array_equal(row[0], other[0])
        np.testing.assert_array_equal(row[2], other[2])
        assert row[1] == other[1] and row[3:] == other[3:]


def test_checkpoint_round_trip_and_inventory(tmp_path, monkeypatch):
    """Reuse small responses as synthetic solve output. No large integrals."""
    cases, _ = rn.schedule()
    retained = rn._retained(BASE, cases)
    assert len(retained) == 40
    with pytest.raises(ValueError, match="mismatched"):
        rn._retained(BASE, {"primary": replace(rn.PRIMARY, nd=11)})
    calls = []

    def contract(grid, n, h, radius, *, jobs, closed_ids):
        assert jobs == 1 and radius == 42
        calls.append(closed_ids)
        return grid.j

    def evaluate(j, trial, jobs, *, orthogonal_open):
        assert orthogonal_open and jobs == 1
        pair, diag = retained[j, "primary"]
        return pair, dict(diag, accepted=True, dimension=rn._dimension(j, trial))

    def screen(j, case):
        assert case == rn.DEUTERON
        for row in rn._read(BASE / "screen.csv"):
            if int(row["J"]) == j and row["radius"] == "42":
                yield dict(row, grid="refined")

    monkeypatch.setattr(rn.ib, "contract", contract)
    monkeypatch.setattr(rn.direct, "evaluate", evaluate)
    monkeypatch.setattr(rn.direct, "screen", screen)
    monkeypatch.setattr(rn, "_parent", lambda b, y, jobs: (b, y))
    checkpoints = tmp_path / "scratch"
    for j in (0, 2):
        b = rn.basis(j)
        assert len(b.rows) == {0: 10028, 2: 13036}[j]
        y = np.zeros((2, 2, 1, 1))
        rn.solve_spin(b, y, checkpoints)
        rn.solve_spin(b, y, checkpoints, resume=True)
        with pytest.raises(ValueError, match="incompatible"):
            rn._load(checkpoints / f"{j}-primary.npz", j, rn.COMPACT)
    assert calls == [list(range(9)), [0, 2, 3, 4, 5, 6, 8]] * 2
    rn.inventory(tmp_path, checkpoints=checkpoints, baseline=BASE)
    out = tmp_path / "scattering"
    assert {p.stem for p in out.glob("*.npz")} == cases.keys()
    assert len(rn._read(out / "diagnostics.csv")) == 46
    assert len(rn._read(out / "screen.csv")) == 72
    assert len(rn._read(out / "transport.csv")) == 8 * 2 * 3
    tails = rn._read(out / "tails.csv")
    assert len(tails) == 4 * len(rn.tail_accuracy.SEPARATIONS)
    assert {row["nd"] for row in tails} == {"12", "13"}
    assert all(row["opposite_sign"] == "False" for row in tails)
    for wave in ("S", "D"):
        peak = [
            max(float(r["relative_error"]) for r in tails if r["wave"] == wave and r["nd"] == n)
            for n in ("12", "13")
        ]
        assert (peak[0] > peak[1]) == (wave == "D")
    for row in rn._read(out / "validation.csv"):
        assert float(row["max_current_relative"]) == float(row["threshold_relative"]) == 0
    for name, case in cases.items():
        if case.grid == "plateau":
            for response in coupled.load(out / f"{name}.npz"):
                old = retained[response.J, name][0][1]
                np.testing.assert_array_equal(response.coefficients, old.coefficients)
    original = retained[0, "primary"][0]
    broken = replace(original[1], coefficients=original[1].coefficients * 1.001)
    with pytest.raises(ArithmeticError, match="did not reproduce"):
        rn._compare(original, (original[0], broken), {})


def test_mapped_word_copy(tmp_path):

    path = tmp_path / "words.npy"
    data = np.arange(4 * 16 * 16, dtype=float).reshape((2, 2, 16, 16))
    np.save(path, data)
    ix = np.ix_([0, 2, 8, 9, 12], [0, 2, 8, 9, 12])
    block = rn._raw(path, 16)[0, 1][ix]
    assert not isinstance(block, np.memmap)
    np.testing.assert_array_equal(block, data[0, 1][ix])
    with pytest.raises(ValueError):
        rn._raw(path, 12)
