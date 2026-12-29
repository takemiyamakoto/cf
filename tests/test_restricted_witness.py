"""Independent sign and quadrature checks on the rejected full projection."""

import csv
from pathlib import Path

import mpmath
import numpy as np
import pytest

from cf import paired_basis, restricted_archive, restricted_match, restricted_witness

ROOT = Path(__file__).resolve().parents[1] / "results/restricted"
DIR = ROOT / "expanded/scattering"


def test_negative_witness_on_two_word_matrices():
    reductions = restricted_archive.load(ROOT / "reduced")
    mp = mpmath.mp.clone()
    mp.dps = 60
    with (DIR / "energy_witness.csv").open() as f:
        archive = list(csv.DictReader(f))
    assert [r["J"] for r in archive] == ["0", "2"]
    for row in archive:
        j = int(row["J"])
        u = reductions[j, 9, 9]
        fresh = restricted_witness.inspect(u, digits=60)
        for field in (
            "total_mev",
            "kinetic_defect_mev",
            "coulomb_defect_mev",
            "mass_defect_mev",
            "projected_positive_mev",
            "restricted_norm",
        ):
            assert float(row[field]) == pytest.approx(fresh[field], rel=1e-12)
        assert fresh["restricted_norm"] > 0
        assert fresh["total_mev"] < -4
        assert fresh["kinetic_defect_mev"] < fresh["total_mev"]
        assert fresh["mass_defect_mev"] > 0 and fresh["projected_positive_mev"] > 0
        assert float(row["discrepancy_mev"]) < 1e-17
        # Directly contract both archived words with the archived coefficients.
        a = restricted_match.apply(u, 32, 18)[0][1, :16, :16, :]
        v = [mp.mpf(row[f"x{i}"]) for i in range(16)]
        q = mp.fsum(v[i] * v[k] * mp.mpf(float(a[i, k, b])) for i, k, b in np.ndindex(a.shape))
        assert float(q) == pytest.approx(fresh["pencil_mev"], rel=1e-14)


def test_taper_gram_vs_radial_quadrature():
    mp = mpmath.mp.clone()
    mp.dps = 48
    with pytest.raises(ValueError):
        restricted_witness._tapered(mp, 32, 0)
    g = restricted_witness._tapered(mp, 32, 12)
    w = paired_basis.widths()
    for i, j in ((-1, -1), (-2, -4), (0, -3)):
        a, b = mp.mpf(float(w[i])), mp.mpf(float(w[j]))

        def radial(r):
            return (
                4 * (a * b) ** mp.mpf(".75") / mp.sqrt(mp.pi) * r * r * mp.exp(-(a + b) * r * r / 2)
            )

        def switch(r):
            t = (r - 20) / 12
            return (1 - t) ** 3 * (1 + 3 * t + 6 * t**2)

        check = mp.quad(radial, [0, 1, 20]) + mp.quad(lambda r: radial(r) * switch(r), [20, 32])
        assert abs(g[i % len(w), j % len(w)] - check) < mp.mpf("1e-34")


def test_taper_limits_and_rejection():
    with (DIR / "taper.csv").open() as f:
        data = list(csv.DictReader(f))
    assert [(int(x["width_fm"]), int(x["J"])) for x in data] == [
        (w, j) for w in range(0, 25, 2) for j in (0, 2)
    ]
    assert max(float(x["min_shifted_mev"]) for x in data) < -2.5
    with (DIR / "energy_witness.csv").open() as f:
        for x, y in zip(data[:2], csv.DictReader(f), strict=True):
            assert x["min_shifted_mev"] == y["total_mev"]
