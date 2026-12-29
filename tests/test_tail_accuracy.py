"""Reference checks for the isolated S- and D-wave diagnostic."""

import csv

import numpy as np
import pytest
from scipy.special import gamma

from cf import cluster_ladder as cl
from cf import coupled_nn, interior_basis, intrinsic, tail_accuracy


@pytest.fixture(scope="module")
def rows(tmp_path_factory):
    path = tmp_path_factory.mktemp("tails") / "radial.csv"
    tail_accuracy.main([str(path)])
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def test_grid_identity_and_signed_errors(rows):
    grids = tail_accuracy.grids()
    for i in range(3):
        assert (
            grids[f"extra{10 + i}" if i else "joint10"]
            == interior_basis._D[10] + cl.EXTRA_D[3 : 3 + i]
        )
    keys = set()
    for row in rows:
        name = row["model"]
        key = (name, row["wave"], float(row["separation_fm"]))
        assert key not in keys
        keys.add(key)
        assert len(grids[name]) == int(row["nd"])
        np.testing.assert_array_equal(np.fromstring(row["lengths_fm"], sep=" "), grids[name])
        x, y = float(row["amplitude"]), float(row["reference"])
        assert y > 0
        assert abs(y - x) == float(row["abs_error"])
        assert x / y == float(row["ratio"])
        assert abs(x / y - 1) == float(row["relative_error"])
        assert (x < 0) == (row["opposite_sign"] == "True")
    assert keys == {
        (name, w, r) for name in grids for w in ("S", "D") for r in np.arange(15, 46.1, 0.5)
    }


def test_normalized_wave_and_asymptotic_scale(rows):
    # Compute reduced radial Gaussians independently by converting x=r/√2
    # to physical r, including the square root of dx/dr.
    fit = coupled_nn.calibrate()
    lengths = interior_basis._D[10]
    b = np.array(lengths)
    state = intrinsic.deuteron(fit, len(b), widths=b)
    for row in rows:
        if row["model"] != "joint10":
            continue
        r = float(row["separation_fm"])
        x = r / np.sqrt(2)
        ell, c = (0, state.s.coeff) if row["wave"] == "S" else (2, state.d.coeff)
        scale = np.sqrt(2 / (b ** (2 * ell + 3) * gamma(ell + 1.5)))
        value = 2 ** (-0.25) * x ** (ell + 1) * np.sum(c * scale * np.exp(-0.5 * (x / b) ** 2))
        assert value == pytest.approx(float(row["amplitude"]), abs=1e-12, rel=1e-8)
        z = coupled_nn.KAPPA * r
        target = fit.asymptotic_s * np.exp(-z)
        if ell:
            target *= fit.eta * (1 + 3 / z + 3 / z**2)
        assert target == pytest.approx(float(row["reference"]), rel=1e-13, abs=0)


def test_shape_and_energy_are_separate_diagnostics(rows):
    selected = {r["model"]: r for r in rows if r["wave"] == "D" and float(r["separation_fm"]) == 33}
    assert float(selected["joint10"]["ratio"]) == pytest.approx(-0.21153, abs=1e-4)
    assert float(selected["extra12"]["binding_shortfall_ev"]) < float(
        selected["extra11"]["binding_shortfall_ev"]
    )
    assert float(selected["extra12"]["relative_error"]) > float(
        selected["extra11"]["relative_error"]
    )
    assert (
        max(
            float(r["relative_error"])
            for r in rows
            if r["model"] == "shape13" and float(r["separation_fm"]) >= 30
        )
        < 0.09
    )


def test_production_grid_and_endpoint_fit(rows):
    lengths = tail_accuracy.grids()["production12"]
    np.testing.assert_array_equal(lengths, np.geomspace(0.455372, 9.258975, 12))
    # Nelder-Mead can terminate at slightly different points on different
    # LAPACK implementations. Replay always uses the specified endpoints.
    np.testing.assert_allclose(tail_accuracy.fit_endpoints(), lengths[::11], atol=1e-4, rtol=0)
    records = [r for r in rows if r["model"] == "production12"]
    assert len(records) == 126
    assert all(r["opposite_sign"] == "False" for r in records)
    assert float(records[0]["binding_shortfall_ev"]) == pytest.approx(2.315286, abs=1e-3)
    for wave, peak in (("S", 0.0511213), ("D", 0.0511111)):
        errors = [float(r["relative_error"]) for r in records if r["wave"] == wave]
        assert max(errors) == pytest.approx(peak, abs=1e-5)


@pytest.mark.parametrize("b,r", [([1, 1], [33]), ([1, 2], [0]), ([1, 2], [np.nan]), ([1, 2], [])])
def test_inconsistent_geometry(b, r):
    with pytest.raises(ValueError):
        tail_accuracy.compare("test", b, r)
