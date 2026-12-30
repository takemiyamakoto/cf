"""Published values, limiting cases and independent sums for the gap table.

Every relative comparison of a small number sets abs=0. The default absolute
tolerance of approx is 1e-12 and would accept any gain or rate used here.
"""

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc

from cf import molecule
from cf.energy import gap
from cf.energy.fuels import DD, DT, KEV_J

ROOT = Path(__file__).parents[1]
REFINED = ROOT / "results/refined"

# NIST PSTAR, protons in hydrogen: energy in MeV, electronic stopping in MeV cm²/g.
# https://physics.nist.gov/PhysRefData/Star/Text/PSTAR-t.html
PSTAR = np.array(
    [
        (0.001, 746.5),
        (0.002, 1056),
        (0.005, 1669),
        (0.01, 2361),
        (0.02, 3084),
        (0.03, 3490),
        (0.05, 3808),
        (0.08, 3702),
        (0.125, 3183),
        (0.2, 2402),
        (0.3, 1753),
        (0.5, 1159),
        (0.75, 847.5),
        (1.0, 676.4),
        (1.5, 489.7),
        (2.0, 388.1),
        (3.0, 278.5),
        (5.0, 182.3),
    ]
)
PROTON_U = sc.physical_constants["proton mass in u"][0]


def pstar_j_m2(energy_kev_u):
    mass_g = 1.00794 / sc.N_A
    x = np.log(np.asarray(energy_kev_u) * PROTON_U / 1e3)
    mev = np.exp(np.interp(x, np.log(PSTAR[:, 0]), np.log(PSTAR[:, 1])))
    return mev * mass_g * 1e-4 * 1e6 * sc.e


def test_transmission_against_textbook_wavelength():
    # pi times the squared reduced wavelength is 656.6 b keV / (A E), A in u.
    for fuel, reduced_u in ((DT, 1.20760), (DD, 1.00678)):
        for e in (5.0, 64.0, 400.0):
            circle_m2 = 656.6e-28 / (reduced_u * e)
            expected = float(fuel.cross_section_m2(e)) / circle_m2
            assert gap.summed_transmission(fuel, e) == pytest.approx(expected, rel=2e-3, abs=0)


def test_dt_resonance_nearly_saturates_one_spin_state():
    # J = 3/2 holds 4 of the 6 spin states. Dividing by 4/6 gives the
    # reaction probability of that one state, which cannot exceed 1.
    e = np.linspace(20, 90, 500)
    resonant = 1.5 * gap.summed_transmission(DT, e)
    assert 0.9 < resonant.max() <= 1.01
    # Its peak lies far above the energy of the largest gain limit.
    assert e[np.argmax(resonant)] > gap.encounter_peak(DT).energy_kev


def test_spin_factors_from_state_counting():
    # Count two-spin states directly, then divide by the smallest multiplet
    # and by the two-fold weight that identical nuclei carry in sigma.
    assert gap._spin_factor(DT, "any") == 3 * 2 / 2
    assert gap._spin_factor(DD, "any") == 3 * 3 / 1 / 2
    assert gap._spin_factor(DT, "random") == 1
    assert gap._spin_factor(DD, "random") == 0.5
    with pytest.raises(ValueError):
        gap._spin_factor(DD, "polarised")


def test_encounter_limits():
    dt, dd = gap.encounter_peak(DT), gap.encounter_peak(DD)
    assert dt.crossing_kev == pytest.approx(10.30, rel=2e-3)
    assert dt.gain == pytest.approx(164, rel=0.01)
    assert dt.energy_kev == pytest.approx(65, rel=0.02)
    assert dd.gain == pytest.approx(0.544, rel=0.01)
    assert dd.crossing_kev is None
    chosen_dt, chosen_dd = (gap.encounter_peak(f, "any") for f in (DT, DD))
    assert chosen_dt.crossing_kev == pytest.approx(8.22, rel=2e-3)
    assert chosen_dd.crossing_kev == pytest.approx(58.7, rel=2e-3)
    # Certain reaction is the most any encounter can give.
    for fuel in (DT, DD):
        e = np.geomspace(*fuel.limits_kev, 500)
        any_spin = gap.encounter_limit(fuel, e, "any")
        assert np.all(any_spin <= fuel.release_kev / e * (1 + 1e-12))
        assert np.all(gap.encounter_limit(fuel, e) <= any_spin)


def test_stopping_against_nist():
    e = PSTAR[:, 0] * 1e3 / PROTON_U
    np.testing.assert_allclose(gap.stopping_j_m2(e), pstar_j_m2(e), rtol=0.02, atol=0)


@pytest.mark.parametrize("fuel, lab", [(DD, 30.0), (DD, 3500.0), (DT, 100.0), (DT, 189.5)])
def test_cold_target_with_nist_stopping_and_a_linear_grid(fuel, lab):
    first = 0.5 / fuel.cm_fraction
    grid = np.linspace(first, lab, 200_001)
    middle = (grid[1:] + grid[:-1]) / 2
    per_kev = fuel.cross_section_m2(middle * fuel.cm_fraction) / pstar_j_m2(middle / gap._D_U)
    reacted = per_kev.sum() * (grid[1] - grid[0]) * KEV_J
    expected = fuel.release_kev * reacted / lab
    assert gap.cold_target_gain(fuel, lab) == pytest.approx(expected, rel=0.03, abs=0)


def test_best_cold_targets():
    gain, lab = gap.best_cold_target(DT)
    assert (gain, lab) == (pytest.approx(8.33e-3, rel=0.01, abs=0), pytest.approx(189.5, rel=0.02))
    # D-D has no maximum inside the fitted energies.
    gain, lab = gap.best_cold_target(DD)
    assert lab == pytest.approx(9800)
    assert gain == pytest.approx(1.11e-3, rel=0.01, abs=0)
    for bad in (0.9, 9801.0, np.nan):
        with pytest.raises(ValueError):
            gap.cold_target_gain(DD, bad)


def test_screening_reduces_to_the_first_order_factor():
    # One collision: exp(B Ue / (2 E^1.5)) to first order in Ue, B in sqrt(keV).
    lab, plain = gap.cold_target(DD, 100.0, points=4000)
    _, small = gap.cold_target(DD, 100.0, screening_kev=1e-4, points=4000)
    slope = np.gradient(small * lab, lab)[2000] / np.gradient(plain * lab, lab)[2000]
    e = lab[2000] / 2
    assert slope - 1 == pytest.approx(31.397 * 1e-4 / (2 * e**1.5), rel=0.01, abs=0)
    # 800 eV matters below 30 keV and little at 100 keV.
    ratio = [
        gap.cold_target_gain(DD, e, screening_kev=0.8) / gap.cold_target_gain(DD, e)
        for e in (10.0, 100.0)
    ]
    assert ratio[0] == pytest.approx(3.55, rel=0.01)
    assert ratio[1] == pytest.approx(1.070, rel=2e-3)


def test_heavy_electrons_against_published_table():
    assert gap.scaled_molecule(1)[0] == pytest.approx(
        molecule.benchmark()["log10_point_rate_s"], abs=1e-6
    )
    # Koonin & Nauenberg (1989), Table 2, a separate potential and solver.
    for mass, log_rate in ((1, -63.5), (2, -40.4), (5, -19.8), (10, -9.1)):
        assert gap.scaled_molecule(mass)[0] == pytest.approx(log_rate, abs=0.2)


def test_heavy_electrons_mesh_and_inverse():
    coarse, fine = gap.scaled_molecule(9.0), gap.scaled_molecule(9.0, dx_a=0.0005)
    assert coarse == pytest.approx(fine, abs=1e-4)
    mass = gap.mass_ratio_for_rate(5.8e-11)
    assert gap.scaled_molecule(mass)[0] == pytest.approx(math.log10(5.8e-11), abs=1e-3)
    for bad in (0.5, 31, math.nan):
        with pytest.raises(ValueError):
            gap.scaled_molecule(bad)


def test_passive_power_and_geometry():
    # Rock-salt PdD has 4 D in a cube of 4.084 Å, and D-D neighbours at a/sqrt(2).
    pairs = 2 / (4.084e-8) ** 3
    assert gap.pair_density_cm3("PdD") == pytest.approx(pairs, rel=1e-9)
    rate = gap.pair_rate_for_power(1.0, pairs)
    assert rate * pairs * 3.65e6 * sc.e == pytest.approx(1.0)
    assert rate == pytest.approx(5.8e-11, rel=0.01, abs=0)
    distance, name = gap.nearest_pair_a()
    # Tetragonal TiD2: neighbours along c/2 with c = 4.39 Å.
    assert (name, distance) == ("TiD2_tet", pytest.approx(4.39 / 2, rel=1e-9))


def test_crystal_archive_is_self_consistent():
    r = gap.crystal_result(REFINED)
    assert r["path"] == gap.PDD
    assert r["gain"] == pytest.approx(3.27e-100, rel=2e-3, abs=0)
    assert r["ceiling"] == pytest.approx(1.23e-52, rel=3e-3, abs=0)
    events = r["rate_s"] * r["duration_s"]
    assert events * 3.65e6 / r["work_ev"] == pytest.approx(r["gain"], rel=0.01, abs=0)
    # Almost all fusions credited to the best pulse would happen without it.
    assert r["thermal_rate_s"] / r["rate_s"] == pytest.approx(0.952, abs=2e-3)


def test_weaker_drive_scores_higher_with_no_more_fusion():
    levels = gap.spectrum(REFINED, gap.PDD)
    strong, weak = (gap.drive(levels, gap.Run(gap.PDD, c)) for c in (0.004, 0.0004))
    # Work falls as the square of the coupling while the rate stays thermal.
    assert weak["gain"] / strong["gain"] == pytest.approx(100, rel=0.01)
    assert weak["mean_rate_s"] == pytest.approx(strong["mean_rate_s"], rel=2e-3, abs=0)
    assert weak["mean_rate_s"] == pytest.approx(weak["thermal_rate_s"], rel=2e-3, abs=0)


def test_published_table_matches_the_code():
    with open(ROOT / "results/breakeven/gap.csv", encoding="utf-8", newline="") as f:
        saved = {r["id"]: r for r in csv.DictReader(f)}
    fresh = [
        *gap._encounters(),
        *gap._targets(),
        *gap._pairs(),
        *gap._crystal(REFINED, []),
        *gap._references(),
    ]
    assert {e.id for e in fresh} == {k for k in saved if not k.startswith("sweep")}
    for e in fresh:
        row = saved[e.id]
        assert float(row["value"]) == pytest.approx(e.value, rel=1e-3, abs=0), e.id
        assert (row["unit"], row["evidence"]) == (e.unit, e.evidence)
    # One slow row per crystal stands in for the rest of the sweep.
    for run in (gap.Run(gap.PDD, 0.25), gap.Run(gap.TID, 0.25)):
        number = gap.RUNS.index(run) + 1
        fresh_run = gap.drive(gap.spectrum(REFINED, run.path), run)
        assert float(saved[f"sweep_{number:02d}_gain"]["value"]) == pytest.approx(
            fresh_run["gain"], rel=1e-3, abs=0
        )


def test_figure(tmp_path):
    with open(ROOT / "results/breakeven/gap.csv", encoding="utf-8", newline="") as f:
        table = [gap.Entry(**dict(r, value=float(r["value"]))) for r in csv.DictReader(f)]
    rows = gap.chart_rows(table)
    assert len(rows) == 10 and all(gain > 0 for _, gain, _ in rows)
    gap.render(table, tmp_path / "gap.png")
    assert (tmp_path / "gap.png").stat().st_size > 50_000
