"""Break-even definition, inverse search, independent solver and archived tables."""

import csv
import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import eV
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import pbdv

from cf import dynamics, pair
from cf.required import checks, model
from cf.required.model import STANDARD, Family, Well

RESULTS = Path(__file__).parents[1] / "results/required"


def table(name):
    with open(RESULTS / f"{name}.csv", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def short():
    # Close enough that the drive changes contact by only a few percent.
    return model.spectrum(Well(0.3, 100.0, 0.2), levels=12)


def test_reference_gain():
    # First row of results/reference/driven.csv.
    b = model.balance(model.spectrum(Well(2.8300676124785427, 37.0, 0.2)))
    assert b.total_gain == pytest.approx(-79.46167290389486, abs=1e-9)
    assert not b.breaks_even


def test_reversed_force_flips_only_the_coupling(short):
    def matrix(s):
        return (s.psi * s.x_a) @ s.psi.T * s.dx_a

    flipped = model.reversed_force(short)
    np.testing.assert_allclose(np.diag(matrix(flipped), 1), -np.diag(matrix(short), 1))
    np.testing.assert_allclose(np.diag(matrix(flipped)), np.diag(matrix(short)))
    np.testing.assert_array_equal(flipped.log10_rates, short.log10_rates)
    np.testing.assert_array_equal(model.reversed_force(flipped).psi, short.psi)


def test_a_weak_drive_cannot_fake_break_even(short):
    drives = [replace(STANDARD, coupling=g) for g in (4e-3, 4e-5)]
    strong, weak = (model.balance(short, d) for d in drives)
    # Work falls by 10^4. Dividing all fusions by it adds four decades of gain.
    assert strong.work_ev / weak.work_ev == pytest.approx(1e4, rel=1e-3)
    assert weak.total_gain - strong.total_gain == pytest.approx(4, abs=0.01)
    # Subtracting the undriven fusions is not enough. A term linear in the
    # force remains, and the ratio still grows as the drive weakens.
    assert weak.window_gain / strong.window_gain > 30
    # The accepted definition does not depend on the strength of a weak drive.
    assert weak.drive_gain == pytest.approx(strong.drive_gain, abs=0.01)


def test_drive_gain_does_not_depend_on_the_window(short):
    brief, long = (
        model.balance(short, replace(STANDARD, coupling=4e-3, ringdown=n)) for n in (1, 400)
    )
    assert brief.drive_gain == pytest.approx(long.drive_gain, abs=1e-3)
    # A long enough window also removes the term linear in the force.
    assert long.window_gain == pytest.approx(10**long.drive_gain, rel=0.05)


def test_afterglow_matches_a_dense_calculation(short):
    drive = replace(STANDARD, relaxation_fs=40.0)
    e = short.energies_ev
    down, up = model.jump_rates(e, drive)
    rates = np.diag(down, 1) + np.diag(up, -1)
    rates -= np.diag(rates.sum(axis=0))
    np.testing.assert_allclose(expm(3 * rates), dynamics._bath(e, drive, 3.0)[0], atol=1e-13)

    # Integrate the bath of cf.dynamics itself over 25 relaxation times.
    rho = dynamics.propagate(short, drive).rho
    start = rho.copy()
    step = 0.02
    population, decay = dynamics._bath(e, drive, step)
    phase = np.exp(-1j * step * (e - e[0]) / dynamics.HBAR)
    free = decay * phase[:, None] * phase.conj()
    a = 10 ** ((short.log10_rates - short.log10_rates.max()) / 2)
    equilibrium = np.diag(dynamics.gibbs(e, drive.temperature_k))
    values = []
    for _ in range(50_001):
        values.append(a @ (rho - equilibrium).real @ a)
        occupied = population @ rho.diagonal().real
        rho = rho * free
        np.fill_diagonal(rho, occupied)
    expected = step * (np.sum(values) - (values[0] + values[-1]) / 2)
    assert model.afterglow(short, drive, start) == pytest.approx(expected, rel=1e-4)


def test_gain_needs_a_drive(short):
    with pytest.raises(ValueError):
        model.balance(short, replace(STANDARD, coupling=0.0))
    with pytest.raises(ValueError):
        model.balance(short, replace(STANDARD, relaxation_fs=math.inf))


@pytest.mark.parametrize(
    "well",
    [Well(0.07, 100.0, 0.2), Well(0.08, 10000.0, math.inf), Well(0.4, 37.0, 0.01)],
)
def test_second_solver_agrees_at_short_distance(well):
    s = model.spectrum(well, levels=12)
    energy, rate = checks.shoot(well, s)
    assert energy == pytest.approx(s.energies_ev[0], abs=1e-6)
    assert rate == pytest.approx(s.log10_rates[0], abs=1e-5)


def test_no_repulsion_matches_parabolic_cylinder_functions():
    d, q = 0.8, 0.1
    a = math.sqrt(pair._KINETIC / q)  # u'' = (z²/4 - nu - 1/2) u with z = (r-d)/a

    def wall(nu):
        return pbdv(nu, -d / a)[0]

    # The wall at r = 0 raises the lowest level very slightly above nu = 0.
    nu = brentq(wall, 0, 1e-3, xtol=1e-18)
    norm = a * quad(lambda z: pbdv(nu, z)[0] ** 2, -d / a, 12, epsabs=0, epsrel=1e-10)[0]
    slope = pbdv(nu, -d / a)[1] / a
    s = model.spectrum(Well(d, 1000 * q, 0.0), levels=6)
    assert s.energies_ev[0] == pytest.approx(q * (nu + 0.5), rel=1e-7)
    assert s.log10_contact_a3[0] == pytest.approx(
        math.log10(slope**2 / norm / (4 * math.pi)), abs=1e-5
    )


def test_screening_limits():
    rates = [
        model.spectrum(Well(0.5, 100.0, length), levels=6).log10_rates[0]
        for length in (0.0, 0.02, 0.2, 10.0, math.inf)
    ]
    assert np.all(np.diff(rates) < 0)
    assert rates[-2] - rates[-1] < 0.1


def test_wells_outside_the_public_range_use_the_same_equations():
    inside = Well(0.5, 100.0, 0.2)
    assert inside.public
    assert not Well(0.2, 100.0, 0.2).public
    assert not Well(0.5, 1000.0, 0.2).public
    assert not Well(0.5, 100.0, math.inf).public
    direct = pair._states(pair._trap(0.5, 0.1, 0.2), 0.5, 0.1, 6, inside.mesh(6))
    np.testing.assert_array_equal(direct.log10_rates, model.spectrum(inside, 6).log10_rates)
    for bad in (
        (0.0, 100.0, 0.2),
        (0.5, math.inf, 0.2),
        (0.5, 100.0, -1.0),
        (0.5, 100.0, math.nan),
    ):
        with pytest.raises(ValueError):
            Well(*bad)


def test_power_counts_every_product():
    rate, pairs = 1e-10, 3e22
    expected = rate * pairs * 3.65e6 * eV
    assert 10 ** model.log10_power(-10.0, pairs) == pytest.approx(expected)
    assert model.pair_density_cm3() == pytest.approx(2.94e22, rel=0.01)


def test_outermost_finds_the_largest_passing_distance():
    grid = np.geomspace(10, 0.1, 9)
    assert model.outermost(lambda x: 2 - x, grid) == pytest.approx(2, rel=1e-3)
    # Passes on [1, 3] and again below 0.2. The outer edge is wanted.
    assert model.outermost(lambda x: max((3 - x) * (x - 1), 0.2 - x), grid) == pytest.approx(
        3, rel=1e-3
    )
    assert model.outermost(lambda x: -x, grid) is None
    with pytest.raises(ValueError):
        model.outermost(lambda x: x, grid)
    with pytest.raises(ValueError):
        model.outermost(lambda x: -x, grid[::-1])


def test_shrinking_bond():
    r, q = model.bond()
    # Measured D2 values: 0.7415 Å and 3115.5 cm^-1, or 386.3 meV.
    assert r == pytest.approx(0.7415, abs=5e-4)
    assert q == pytest.approx(386.3, rel=0.002)
    assert model.bond_quantum(r) == pytest.approx(q)
    # Same force constant scaling as energy / length² with energy ~ 1 / length.
    assert model.bond_quantum(r / 4) == pytest.approx(8 * q)
    well = Family(None, 0.2).well(r / 4)
    assert (well.quantum_mev, well.screening_a) == (pytest.approx(8 * q), 0.2)


# Archived tables


def test_archived_crossings_meet_their_tests():
    rows = table("crossings")
    assert len({(r["quantum_mev"], r["screening_a"]) for r in rows}) == 72
    summary = json.loads((RESULTS / "summary.json").read_text(encoding="utf-8"))
    for r in rows:
        if r["criterion"] in ("power", "drive") and r["distance_a"]:
            assert abs(float(r[f"{r['criterion']}_margin"])) < 0.05
        if r["distance_a"]:
            assert float(r["log10_events"]) < -2  # no depletion of the pair
            assert float(r["balance_error_ev"]) < 1e-9
            assert float(r["top_level_share"]) < 1e-5
    chosen = next(
        r
        for r in rows
        if (r["quantum_mev"], r["screening_a"], r["criterion"]) == ("100.0", "0.2", "power")
    )
    s = model.spectrum(Well(float(chosen["distance_a"]), 100.0, 0.2))
    assert model.power_margin(s, summary["pairs_cm3"]) == pytest.approx(
        float(chosen["power_margin"]), abs=1e-5
    )


def test_drive_break_even_is_always_stricter():
    rows = table("crossings")
    drive, power = (
        {(r["quantum_mev"], r["screening_a"]): r["distance_a"] for r in rows if r["criterion"] == c}
        for c in ("drive", "power")
    )
    for key, d in drive.items():
        assert power[key]
        assert not d or float(d) < float(power[key])


def test_archived_numerical_checks():
    rows = table("checks")
    assert len({r["case"] for r in rows}) == 16
    for r in rows:
        fewer = r["change"] == "40% fewer levels"
        assert abs(float(r["power_shift"])) < (0.5 if fewer else 1e-3)
        if r["drive_shift"]:
            assert abs(float(r["drive_shift"])) < (0.5 if fewer else 1e-2)
        if r["change"].startswith("second solver"):
            assert abs(float(r["power_shift"])) < 1e-4


def test_known_pairs_fall_short_with_any_repulsion():
    rows = table("materials")
    assert {r["name"] for r in rows} >= {"PdD", "TiD2", "NdNiInD1.19", "D2"}
    repelled = [r for r in rows if float(r["screening_a"]) > 0]
    assert max(float(r["drive_margin"]) for r in repelled) < -15
    assert max(float(r["power_margin"]) for r in repelled) < 0
    # Computed screening, or the stronger trial value of the reference scan.
    usual = [r for r in repelled if r["screening_case"] != "what-if, beam fit"]
    assert max(float(r["power_margin"]) for r in usual) < -45


def test_drive_break_even_needs_extreme_distances():
    passed = [r for r in table("crossings") if r["criterion"] == "drive" and r["distance_a"]]
    repelled = [r for r in passed if float(r["screening_a"]) > 0]
    assert len(repelled) == 63
    assert max(float(r["distance_a"]) for r in repelled) < 0.012
    # Only the shrinking bond gets there without leaving the model's range.
    assert {r["quantum_mev"] for r in repelled if r["scope"] == "inside"} == {"bond"}
    # By then the undriven pairs already release far more than the target power.
    assert min(float(r["power_margin"]) for r in repelled) > 14
