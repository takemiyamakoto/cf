"""Check isotope swapping, unequal-mass motion and energy accounting.

Rates here are near 1e-84. Compare base-10 logarithms, because the default
absolute tolerance of pytest.approx would accept any value that small.
"""

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc

from cf import barrier, dynamics, molecule, pair
from cf.energy import isotopes as iso

RESULTS = Path(__file__).parents[1] / "results" / "isotopes"
NAME = "TiD2_v2_1_+0.0200_8-9"


@pytest.fixture(scope="module")
def path():
    return iso.load(NAME, Path(__file__).parents[1] / "results" / "refined")


@pytest.fixture(scope="module")
def spectra(path):
    cases = [(iso.DD, "free"), *((iso.PD, m) for m in iso.MOTIONS)]
    return {(p.name, m): iso.spectrum(path[1], p, m) for p, m in cases}


def table(name):
    with (RESULTS / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def constants():
    return tuple(getattr(pair, name) for name in iso._PATCHED)


def test_masses_and_energy_release():
    u = sc.atomic_mass
    assert iso.PD.reduced_mass_kg / u == pytest.approx(0.671407, abs=1e-6)
    assert iso.PD.midpoint_mass_kg / u == pytest.approx(0.755207, abs=1e-6)
    assert iso.DD.reduced_mass_kg == pytest.approx(iso.DD.midpoint_mass_kg, rel=1e-12, abs=0)
    assert iso.DD.asymmetry == 0
    assert iso.PD.asymmetry == pytest.approx(1 / 3, abs=2e-3)
    assert iso.PD.release_ev == pytest.approx(5.493e6, abs=1e3)
    assert iso.DT.release_ev == pytest.approx(17.589e6, abs=1e3)
    assert iso.DD.release_ev == dynamics.FUSION_EV


@pytest.mark.parametrize("pair_", iso.PAIRS, ids=lambda p: p.name)
def test_contact_coefficient_against_koonin_table(pair_):
    # Compare S(0)/A so that their older S(0) values do not enter.
    old_s0 = {"D-D": 1.1e5, "p-D": 0.25, "D-T": 1.1e7}[pair_.name]
    expected = math.log10(iso.KOONIN[pair_.name][0] / old_s0)
    assert math.log10(pair_.contact_a3_s * 1e-24 / pair_.s0_ev_b) == pytest.approx(
        expected, abs=0.02
    )


def test_swap_restores_constants_after_errors_and_nesting():
    before = constants()
    with pytest.raises(RuntimeError):
        with iso.swapped(iso.PD):
            inside = constants()
            with iso.swapped(iso.DT, "midpoint"):
                assert pair._MU == iso.DT.midpoint_mass_kg
                # The contact coefficient always uses the true reduced mass.
                assert pair.CONTACT_A3_S == iso.DT.contact_a3_s
            assert constants() == inside
            raise RuntimeError
    assert constants() == before
    with pytest.raises(ValueError), iso.swapped(iso.PD, "sideways"):
        pass
    assert constants() == before
    with iso.swapped(iso.DD):
        np.testing.assert_allclose(constants(), before, rtol=1e-12, atol=0)


def test_swapped_mass_reaches_an_exact_coulomb_solution():
    # A Coulomb charge in an oscillator with u = C r(1+br)exp(-b²r²/2).
    with iso.swapped(iso.PD):
        c, quantum = pair._KINETIC, 0.1
    assert c == pytest.approx(sc.hbar**2 / (2 * iso.PD.reduced_mass_kg) / sc.eV * 1e20, rel=1e-12)
    b = math.sqrt(quantum / (2 * c))
    charge = 2 * c * b

    def hooke(r):
        return charge / r + c * b**4 * r**2

    with iso.swapped(iso.PD):
        s = pair._states(hooke, 0.0, quantum, 1, 0.001, charge=charge)
    contact = -math.log10(4 * math.pi * (1 + 5 * math.sqrt(math.pi) / 8) / b**3)
    assert s.energies_ev[0] == pytest.approx(5 * c * b**2, rel=1e-6)
    assert s.log10_contact_a3[0] == pytest.approx(contact, abs=1e-5)
    rate = contact + math.log10(iso.PD.contact_a3_s)
    assert s.log10_rates[0] == pytest.approx(rate, abs=1e-5)


def test_free_molecules_match_published_rates():
    rows = {r["pair"]: r for r in iso.molecules()}
    control = molecule.benchmark()
    assert rows["D-D"]["log10_point_rate_s"] == pytest.approx(control["log10_point_rate_s"])
    assert rows["D-D"]["log10_matched_rate_s"] == pytest.approx(
        control["log10_matched_convention_rate_s"], abs=1e-9
    )
    assert rows["p-D"]["log10_matched_rate_s"] == pytest.approx(-55.0, abs=0.1)
    assert rows["D-T"]["log10_matched_rate_s"] == pytest.approx(-68.9, abs=0.3)
    fine = {r["pair"]: r for r in iso.molecules(dx_a=0.0005)}
    for name, row in rows.items():
        assert fine[name]["log10_point_rate_s"] == pytest.approx(
            row["log10_point_rate_s"], abs=1e-6
        )


def test_tether_adds_the_midpoint_spring(path):
    surface = path[1]
    d = surface.reference
    tether = iso.Tethered(surface, iso.PD)
    r = np.array([0.3, 1.1, d])
    # A pair closing to r moves its midpoint by asymmetry*(d-r)/2 against 4V''.
    slide = iso.PD.asymmetry * (d - r) / 2
    np.testing.assert_allclose(
        tether(r) - surface(r), 0.5 * 4 * tether.curvature * slide**2, atol=1e-9
    )
    assert iso.Tethered(surface, iso.DD).spring == 0


def test_barrier_action_explains_the_isotope_gain(path, spectra):
    # The WKB exponent uses quadrature and never touches the wavefunction solver.
    record, surface = path
    knots = [*surface.radii, *(p["r_a"] for p in record["points"])]
    decades, ground = {}, {}
    for p in (iso.DD, iso.PD):
        s = spectra[p.name, "free"]
        with iso.swapped(p):
            decades[p.name] = barrier.action(surface, s.energies_ev[0], knots)[2].sum()
        ground[p.name] = s.log10_contact_a3[0]
    exponent = decades["D-D"] - decades["p-D"]
    assert exponent > 15
    assert ground["p-D"] - ground["D-D"] == pytest.approx(exponent, abs=0.5)


def test_unequal_masses_order_the_three_motions(spectra):
    rates = [pair.thermal_log10_rate(spectra["p-D", m], 300) for m in iso.MOTIONS]
    assert rates[0] > rates[1] > rates[2]
    assert rates[2] > pair.thermal_log10_rate(spectra["D-D", "free"], 300)


def test_drive_accounting(path, spectra):
    s = spectra["p-D", "free"]
    settings = dict(wall_ev=float(path[1](path[1].outer)), density_cm3=2.0e22, steps=40)
    row = iso.drive(s, iso.PD, coupling=0.04, phase_deg=0.0, **settings)
    events = row["log10_rate_s"] + math.log10(row["duration_fs"] * 1e-15)
    work = math.log10(row["positive_work_ev"])
    assert row["log10_events"] == pytest.approx(events, abs=1e-9)
    assert row["log10_gain"] == pytest.approx(
        events + math.log10(iso.PD.release_ev) - work, abs=1e-9
    )
    # Fusion power over drive power is the same gain.
    assert row["log10_power_w_cm3"] - math.log10(row["drive_power_w_cm3"]) == pytest.approx(
        row["log10_gain"], abs=1e-9
    )
    thermal = 10 ** (row["log10_thermal_rate_s"] - row["log10_rate_s"])
    assert row["excess_sign"] == 1
    assert row["log10_excess_gain"] == pytest.approx(
        row["log10_gain"] + math.log10(1 - thermal), abs=1e-9
    )
    assert row["log10_excess_power_w_cm3"] - row["log10_power_w_cm3"] == pytest.approx(
        row["log10_excess_gain"] - row["log10_gain"], abs=1e-9
    )
    # A weak drive raises gross gain with thermal events that it did not cause.
    weak = iso.drive(s, iso.PD, coupling=0.001, phase_deg=0.0, **settings)
    assert weak["log10_gain"] > row["log10_gain"]
    assert weak["log10_excess_gain"] < weak["log10_gain"] - 0.5


def test_trust_rejects_edge_contact_and_basis_changes():
    def rows(edge, gain):
        key = dict(path="x", pair="p-D", phase_deg=0.0, cycles=3, coupling=0.1)
        return [
            dict(**key, levels=n, edge_contact_fraction=e, log10_gain=g)
            for n, e, g in zip((40, 64, 96), edge, gain, strict=True)
        ]

    def accepted(edge, gain):
        return {r["trusted"] for r in iso.trust(rows(edge, gain))}

    assert accepted((0.9, 1e-3, 1e-9), (-90, -80, -80.01)) == {True}
    assert accepted((0.9, 1e-3, 0.5), (-90, -80, -80.01)) == {False}
    assert accepted((0.9, 0.5, 1e-9), (-90, -80, -80.01)) == {False}
    assert accepted((0.9, 1e-3, 1e-9), (-90, -80, -79.9)) == {False}


def test_archive_reproduces(path, spectra):
    s, surface = spectra["p-D", "free"], path[1]
    stored = [
        r
        for r in table("driven.csv")
        if (r["path"], r["pair"], r["motion"]) == (NAME, "p-D", "free")
    ]
    assert [float(r["phase_deg"]) for r in stored] == [0, 90, 180, 270]
    row = iso._pulses(s, surface, NAME, iso.PD, "free", iso.BASE, (0.0,), coupling=0.04)[0]
    for field in ("log10_gain", "log10_rate_s", "log10_excess_gain", "log10_power_w_cm3"):
        assert float(stored[0][field]) == pytest.approx(row[field], abs=1e-6)


def test_archive_covers_every_path_and_stays_below_break_even():
    names = set(iso._tasks())
    driven, thermal, paths = table("driven.csv"), table("thermal.csv"), table("paths.csv")
    assert len(names) == 39
    assert {r["path"] for r in paths} == names
    assert len(driven) == 39 * 5 * 4
    assert len(thermal) == 39 * 5 * 2
    assert max(float(r["log10_gain"]) for r in driven) < -80
    for r in paths:
        assert float(r["log10_gain"]) > float(r["log10_gain_harmonic"])
        assert float(r["log10_gain_harmonic"]) > float(r["log10_gain_midpoint"])
        assert float(r["log10_gain"]) > float(r["log10_gain_dd"]) > float(r["log10_gain_dt"])


def test_six_channel_ratio_is_the_identical_particle_factor():
    # A free D-D beam has an exchange factor of two that two separate sites lack.
    expected = 2 * 110 / (56.4 + 61.9)
    rows = table("channels.csv")
    assert len(rows) == 39
    for row in rows:
        for field in ("min_rate_ratio", "max_rate_ratio"):
            assert float(row[field]) == pytest.approx(expected, rel=0.005, abs=0)
        assert 1.84 < float(row["min_gain_ratio"]) <= float(row["max_gain_ratio"]) < 1.86


def test_harder_drives_accept_only_supported_gains():
    rows = table("drives.csv")
    assert {r["pair"] for r in rows} == {"p-D", "D-D"}
    accepted = [r for r in rows if r["trusted"] == "True"]
    assert 0 < len(accepted) < len(rows)
    assert max(float(r["edge_contact_fraction"]) for r in accepted) < iso.MAX_EDGE
    assert max(abs(float(r["last_basis_change_log10"])) for r in accepted) < iso.MAX_SHIFT
    for r in rows:
        inside = float(r["contact_energy_ev"]) <= iso.lattice_limit_ev(r["material"])
        assert (r["within_lattice"] == "True") == inside
    best = max(float(r["log10_gain"]) for r in accepted if r["within_lattice"] == "True")
    assert best == pytest.approx(-78.54, abs=0.01)
    assert max(float(r["log10_gain"]) for r in accepted) < -69


def test_readme_quotes_the_archive():
    text = (RESULTS / "README.md").read_text(encoding="utf-8")
    best = table("paths.csv")[0]
    superscript = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    for field in ("log10_rate_s", "log10_gain", "log10_gain_midpoint"):
        value = float(best[field])
        power = math.floor(value)
        quoted = f"{10 ** (value - power):.1f} × 10{str(power).translate(superscript)}"
        assert quoted in text


def test_best_paths_are_numerically_converged():
    rows = [r for r in table("convergence.csv") if r["check"] != "reference"]
    assert {r["check"] for r in rows} == set(iso.CHECKS)
    assert len({r["material"] for r in rows}) == 10
    assert max(abs(float(r["gain_change_log10"])) for r in rows) < 0.01
