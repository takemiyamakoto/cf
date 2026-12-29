"""Check lossless replay and refusal of incomplete or incompatible reductions."""

import csv
import shutil
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from cf import paired_reduction, restricted_archive

RESULTS = Path(__file__).resolve().parents[1] / "results"
ARCHIVE = RESULTS / "restricted/reduced"


def test_exact_round_trip(tmp_path):
    records = restricted_archive.load(ARCHIVE)
    assert len(records) == 20
    # Deliberately exercise distinct bits in the lower and upper triangles.
    low = records[0, 3, 9].forms[0][1]
    low[0, 1], low[1, 0] = 0.0, -0.0
    low[2, 3], low[3, 2] = 1e-25, np.nextafter(1e-25, 0.0)
    restricted_archive.save(tmp_path, records)
    replay = restricted_archive.load(tmp_path)
    assert replay.keys() == records.keys()
    for key, original in records.items():
        u = replay[key]
        assert isinstance(u, paired_reduction.Reduced)
        assert u.j == key[0] and u.dimension == original.dimension
        assert u.checks == original.checks
        assert isinstance(u.forms, tuple) and isinstance(u.coefficients, list)
        for name in ("energies", "energy_low", "forms", "coefficients"):
            before, after = (np.asarray(getattr(v, name)) for v in (original, u))
            assert before.dtype == after.dtype == np.float64
            np.testing.assert_array_equal(before.view(np.uint64), after.view(np.uint64))


def test_archive_matches_original_refinement_diagnostics():
    records = restricted_archive.load(ARCHIVE)
    with (RESULTS / "paired/expanded/scattering/refinement.csv").open(newline="") as f:
        reference = list(csv.DictReader(f))
    assert len(reference) == 120
    for row in reference:
        key = tuple(int(row[name]) for name in ("J", "grid", "closed"))
        u = records[key]
        assert u.dimension == int(row["dimension"])
        (check,) = [r for r in u.checks if r["form"] == row["form"]]
        for name in (
            "initial_residual",
            "last_relative_correction",
            "iterations",
            "max_form_correction",
        ):
            assert check[name] == (float(row[name]) if row[name] else None)


def test_reject_bad_grid_and_dimension(tmp_path):
    records = restricted_archive.load(ARCHIVE)
    with pytest.raises(ValueError, match="complete"):
        restricted_archive.load(tmp_path)
    key = (0, 3, 9)
    u = records.pop(key)
    with pytest.raises(ValueError, match="complete"):
        restricted_archive.save(tmp_path, records)
    records[key] = replace(u, dimension=u.dimension + 1)
    with pytest.raises(ValueError, match="dimensions"):
        restricted_archive.save(tmp_path, records)
    assert not list(tmp_path.glob("*.npz"))


def test_reject_incompatible_arrays(tmp_path):
    shutil.copytree(ARCHIVE, tmp_path, dirs_exist_ok=True)
    path = tmp_path / "j0-k3-c9.npz"
    with np.load(path, allow_pickle=False) as z:
        arrays = dict(z)
    bad_bits = arrays["matrix_bits"].copy()
    bad_bits[0, 1, 0, 0] = np.float64(np.nan).view(np.uint64)
    for name, value, reason in (
        ("header", arrays["header"] + 1, "header"),
        ("widths", arrays["widths"][::-1], "widths"),
        ("energy_low", arrays["energy_low"].astype(np.float32), "energy_low"),
        ("matrix_bits", arrays["matrix_bits"][:9], "matrix_bits"),
        ("matrix_bits", bad_bits, "nonfinite"),
        ("last_relative_correction", np.ones(6), "checks"),
        ("energies", np.array([None], dtype=object), "allow_pickle=False"),
    ):
        np.savez_compressed(path, **{**arrays, name: value})
        with pytest.raises(ValueError, match=reason):
            restricted_archive.load(tmp_path)
