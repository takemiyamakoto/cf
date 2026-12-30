"""Published distances, site bookkeeping and rank statistics of the added hydrides."""

import csv
import math
from pathlib import Path

import numpy as np
import pytest

from cf import hydrides, pair
from cf.crystals import catalog, shells
from cf.hydrides import ranking

RESULTS = Path(__file__).parents[1] / "results" / "hydrides"
RECORDS = hydrides.records()


@pytest.fixture(scope="module")
def added():
    return hydrides.load()


def _table(name):
    with (RESULTS / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def test_every_number_has_a_source_and_a_basis(added):
    assert 10 <= len(added) <= 20
    assert not set(added) & set(catalog())
    for r in RECORDS.values():
        for part in ("cell", "positions", "mode"):
            assert r[f"{part}_source"].startswith("https://")
            assert r[f"{part}_basis"] in {"measured", "calculated", "symmetry", "mixed", "assumed"}
        for value, source in (
            ("closest_published_a", "closest_source"),
            ("metal_d_a", "metal_d_source"),
        ):
            assert (r[value] is None) == (r[source] is None)
        assert r["mode_isotope"] in {"H", "D"}
        assert r["ambient"] in {"yes", "no", "not stated", "only when cold"}
        assert (r["pressure_gpa"] > 1) == (r["ambient"] == "no")
        assert (r["ambient"] == "not stated") == (r["ambient_source"] is None)


@pytest.mark.parametrize("name", [n for n, r in RECORDS.items() if r["closest_published_a"]])
def test_closest_pair_matches_the_published_distance(added, name):
    r = RECORDS[name]
    first = shells(added[name].crystal)[0].distance_a
    assert first == pytest.approx(r["closest_published_a"], abs=r["closest_tolerance_a"])


@pytest.mark.parametrize("name", [n for n, r in RECORDS.items() if r["metal_d_a"]])
def test_metal_distance_matches_the_published_value(added, name):
    assert hydrides.closest_metal_a(added[name]) == pytest.approx(
        RECORDS[name]["metal_d_a"], abs=0.03
    )


def test_every_structure_has_an_independent_distance_check_or_says_why():
    unchecked = {n for n, r in RECORDS.items() if not (r["closest_published_a"] or r["metal_d_a"])}
    # No distance was found for these in an opened source. See docs/hydrides.md.
    assert unchecked == {"ZrV2D6", "D3S", "YD6", "LaD10"}


def test_symmetry_fixed_distances(added):
    for name, factor in {
        "D3S": 1 / 2,
        "YD6": 1 / math.sqrt(8),
        "VD2": 1 / 2,
        "RhD": 1 / math.sqrt(2),
        "LaD3": math.sqrt(3) / 4,
        "AlD3_109GPa": 1 / 2,
    }.items():
        cell = added[name].crystal.atoms.cell.lengths()
        assert shells(added[name].crystal)[0].distance_a == pytest.approx(factor * cell[0])


def test_cells_have_the_stated_composition(added):
    expected = {"LaNiInD": 4 / 9, "ZrV2D6": 2, "UD3": 3, "K2ReD9": 3, "CeD9": 9, "LaD10": 10}
    for name, ratio in expected.items():
        crystal = added[name].crystal
        others = np.count_nonzero(crystal.atoms.numbers != 1)
        assert crystal.deuteron_count / others == pytest.approx(ratio)


def test_partly_filled_alternatives_are_not_counted_as_pairs(added):
    """Dropped ZrV2D6 sites lie too close to kept ones to be filled together."""
    full = hydrides.cell(RECORDS["ZrV2D6"], minor=True)
    deuterons = np.flatnonzero(full.numbers == 1)
    distance = full.get_all_distances(mic=True)[np.ix_(deuterons, deuterons)]
    np.fill_diagonal(distance, np.inf)
    filled = full.arrays["filled"][deuterons]
    assert distance.min() < 1.2
    for i, row in enumerate(distance):
        blockers = np.flatnonzero(row < 1.4)
        if filled[i] < 0.5:
            assert np.any(filled[blockers] > 0.5)
        else:
            assert np.all(filled[blockers] < 0.5)
            assert np.all(filled[blockers] + filled[i] < 1.02)
    assert shells(added["ZrV2D6"].crystal)[0].distance_a > 2


def test_closest_pairs_must_often_be_filled_together(added):
    shares = {n: hydrides.filled_pairs(h) for n, h in added.items()}
    assert shares["ZrV2D6"] == pytest.approx(0.742 + 0.86 - 1, abs=0.1)
    assert shares["LaNiInD"] == pytest.approx(2 * 0.919 - 1)
    assert min(shares.values()) > 0.5


def test_isotope_scaling_and_mode_ranges(added):
    assert hydrides.ISOTOPE == pytest.approx(0.70738, abs=1e-5)
    low, middle, high = added["VD2"].modes_mev
    assert middle == pytest.approx(165 * hydrides.ISOTOPE)
    assert (low, high) == pytest.approx((0.9 * middle, 1.1 * middle))
    assert added["YD6"].modes_mev == (45, 93.5, 142)
    for h in (hydrides.originals() | added).values():
        assert h.modes_mev[0] < h.modes_mev[1] < h.modes_mev[2]
        assert h.crystal.quantum_mev == pytest.approx(h.modes_mev[1])


def test_truncated_shell_sum_matches_the_full_sum(added):
    """The skipped outer shells do not change the volume rate."""
    crystal = added["VD2"].crystal
    first, volume, used, _ = ranking.rates(crystal, 115, 0.6)
    full = 0.0
    for s in shells(crystal):
        spectrum = pair.solve(s.distance_a, 115, 0.6)
        full += s.pairs_per_cell * 10 ** pair.thermal_log10_rate(spectrum, 300)
    assert volume == pytest.approx(
        math.log10(full) + math.log10(1e24 / crystal.atoms.get_volume()), abs=1e-5
    )
    assert first < volume and used <= len(shells(crystal))


def test_ranks_and_settled_pairs():
    values = np.array([[3.0, 1.0, 2.0], [1.0, 3.0, 2.0]])
    np.testing.assert_array_equal(ranking.ranks(values), [[1, 3, 2], [3, 1, 2]])
    certain = np.tile([3.0, 2.0, 1.0], (10, 1))
    assert ranking._settled(certain, ["catalog", "ambient", "pressure"]) == [1, 1]
    assert ranking._settled(values, ["catalog", "ambient", "pressure"]) == [0, 0]


def test_archived_scan_is_complete_and_reproducible(added):
    rows = _table("rates.csv")
    crystals = ranking.structures()
    assert len(rows) == len(crystals) * len(ranking.SCREENING_A) * ranking.MODES
    assert max(float(r["top_share"]) for r in rows) < 1e-3
    row = next(r for r in rows if r["crystal"] == "NdNiInD")
    direct = ranking.rates(
        crystals["NdNiInD"].crystal, float(row["quantum_mev"]), float(row["screening_a"])
    )
    assert float(row["log10_pair_s"]) == pytest.approx(direct[0], abs=1e-6)
    assert float(row["log10_volume_s_cm3"]) == pytest.approx(direct[1], abs=1e-6)


def test_archived_checks_are_small_compared_with_the_spread():
    rows = _table("checks.csv")
    assert {r["check"] for r in rows} == {"finer direct solve", "archived reference scan"}
    assert max(abs(float(r["difference"])) for r in rows) < 0.2


def test_archived_table_matches_the_structures(added):
    rows = {r["crystal"]: r for r in _table("structures.csv")}
    assert set(rows) == set(ranking.structures())
    for name, h in added.items():
        assert float(rows[name]["distance_a"]) == pytest.approx(shells(h.crystal)[0].distance_a)
    assert min(float(r["orders_short_of_1w_cm3"]) for r in rows.values()) > 40
