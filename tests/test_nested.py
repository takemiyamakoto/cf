"""Nested compact bases, no change to the external channels or forces."""

import csv
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from cf import coupled, coupled_study, nested
from cf import four_body as fb
from cf import tensor_basis as tb

ROOT = Path(__file__).resolve().parents[1] / "results"
ARCHIVE = ROOT / "resolved/nested/scattering"


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


@pytest.mark.parametrize("spin", [0, 1, 2])
def test_sobol_prefixes(spin):
    # A single dummy primitive per channel suffices to check column ordering,
    # the spin labels, directions and the Sobol sequence across powers of two.
    intrinsic = [([(np.eye(2), i, 1.0)], np.eye(3)) for i in range(3)]
    widths = np.geomspace(0.1, 2.0, nested.SETTINGS[2])
    bases = [tb.basis(intrinsic, widths, n, nested.SETTINGS[4], spin) for n in nested.SIZES]
    for a, b in zip(bases[:-1], bases[1:], strict=True):
        for attr in ("a", "axis", "labels"):
            np.testing.assert_array_equal(getattr(a, attr), getattr(b, attr)[: len(a.a)])
        assert a.contraction.shape == (len(a.a), len(a.a))
        np.testing.assert_array_equal(a.contraction.diagonal(), 1.0)


@pytest.mark.skipif(
    shutil.which(os.environ.get("CXX", "c++")) is None, reason="building kernels requires C++17"
)
def test_rebuild_small_prefix(monkeypatch):
    # Rebuild every block in the smaller space, independent of prefix().
    monkeypatch.setattr(nested, "SETTINGS", (6, 4, 10, 26, 13, 10.0))
    monkeypatch.setattr(nested, "DEGREE", 36)
    full = nested.build(26, 1)
    small = nested.build(12, 1)
    sliced = nested.prefix(full, 12)
    for field in ("diagonal", "sd", "dd", "hyper"):
        expected = getattr(small, field)
        actual = getattr(sliced, field)
        assert actual.keys() == expected.keys()
        for k, v in expected.items():
            np.testing.assert_allclose(actual[k], v, atol=1.0e-12, rtol=1.0e-13)
    p, _ = nested.solve(full, 12)
    q, _ = nested.solve(small, 12)
    for a, b in zip(p, q, strict=True):
        np.testing.assert_allclose(a.react(40.0e-6)[1], b.react(40.0e-6)[1], rtol=1.0e-7, atol=0.0)
    with pytest.raises(ValueError, match="prefix"):
        nested.prefix(full, 27)


def test_archived_sequence():
    rows = read(ARCHIVE / "convergence.csv")
    assert list(nested.SIZES) == [int(r["compact"]) for r in rows]
    assert read(ARCHIVE / "sequence.csv") == [
        dict(series="compact", case=r["case"], size=r["compact"]) for r in rows
    ]
    previous = None
    for r in rows:
        name = r["case"]
        size = int(r["compact"])
        x, y = coupled.load(ARCHIVE / f"{name}.npz")
        assert x.J == 0 and y.J == 2 and not x.fixed and not y.fixed
        assert len(x.poles) == 4 * nested.DEGREE + 2 * size
        assert len(y.poles) == 7 * nested.DEGREE + 4 * size
        assert float(r["four_body_mev"]) == nested.FORCE
        assert float(r["norm_cut"]) == nested.TOL
        assert float(r["min_norm"]) > 0.0
        np.testing.assert_array_equal(x.release, y.release)
        assert x.radius == y.radius == nested.RADIUS
        components = np.concatenate([fb.threshold(x)[1], 5 * fb.threshold(y)[1]])
        np.testing.assert_allclose(
            components,
            [float(r[k + "_kev_b"]) for k in coupled_study.LABELS],
            rtol=1.0e-9,
            atol=0.0,
        )
        totals = components.reshape(-1, 2).sum(axis=0)
        np.testing.assert_allclose(
            totals, [float(r[k + "_kev_b"]) for k in ("sp", "sn")], rtol=1.0e-9
        )
        if previous is not None:
            pa, pb, pt = previous
            np.testing.assert_array_equal(x.release, pa.release)
            for smaller, larger in [(pa, x), (pb, y)]:
                # Poincaré separation for the generalized Ritz pairs. This
                # also checks that no refit spoils the variational sequence.
                a, b = smaller.poles, larger.poles
                tol = 1.0e-6 * np.maximum(1.0, abs(a))
                assert np.all(b[: len(a)] <= a + tol)
                assert np.all(a <= b[-len(a) :] + tol)
            change = np.max(abs(totals / pt - 1))
            assert change == pytest.approx(float(r["max_branch_change"]), abs=1.0e-9)
            worst = max(
                float(r[key])
                for key in ("max_branch_change", "max_partial_change", "max_flux_change")
            )
            assert r["step_below_one_percent"] == str(worst < 0.01)
        previous = x, y, totals
    assert rows[-1]["case"] == "primary"
    assert rows[-1]["step_below_one_percent"] == "False"
