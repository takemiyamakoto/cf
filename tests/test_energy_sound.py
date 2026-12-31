"""Squeeze and fusion rate of a crystal in a sound wave, and the published tables."""

import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc
from scipy.special import iv

from cf.energy import sound

ROOT = Path(__file__).resolve().parents[1]
REFINED, OUT = ROOT / "results/refined", ROOT / "results/sound"


def table(name):
    with (OUT / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def rates():
    return sound.archived_rates(REFINED / "thermal.csv")


def test_weak_squeeze_follows_the_bulk_modulus():
    pressure, energy = sound.squeeze(200.0, 1e-5)
    assert pressure == pytest.approx(3 * 200.0 * 1e-5, rel=1e-3, abs=0)
    assert energy == pytest.approx(200.0 / sound.GPA * (3e-5) ** 2 / 2, rel=1e-3, abs=0)


@pytest.mark.parametrize("stiffening", sound.STIFFENING)
def test_pressure_is_the_slope_of_the_energy(stiffening):
    step = 1e-5
    lower, upper = (sound.squeeze(200.0, 0.1 + d, stiffening)[1] for d in (-step, step))
    volume = (0.9 + step) ** 3 - (0.9 - step) ** 3
    expected = sound.squeeze(200.0, 0.1, stiffening)[0]
    assert (upper - lower) / volume * sound.GPA == pytest.approx(expected, rel=1e-6)


def test_ringing_ball_has_a_free_surface_and_yields_where_expected():
    # Rebuild the vibration from its displacement alone, with numerical derivatives.
    young, poisson, limit = 121.0, 0.39, 0.5
    shear = young / (2 * (1 + poisson))
    lame = young * poisson / ((1 + poisson) * (1 - 2 * poisson))

    def stress(x):
        u, h = lambda y: (math.sin(y) - y * math.cos(y)) / y**2, 1e-5
        radial, hoop = (u(x + h) - u(x - h)) / (2 * h), u(x) / x
        pull = lame * (radial + 2 * hoop) + 2 * shear * radial
        return pull, 2 * shear * abs(radial - hoop), hoop

    x = np.linspace(0.02, 3.1, 3081)
    pull, shape, hoop = np.array([stress(y) for y in x]).T
    edge = np.flatnonzero(pull < 0)[0]  # the first free surface
    expected = hoop[0] * limit / shape[: edge + 1].max()
    assert sound.ball_strain(limit, young, poisson) == pytest.approx(expected, rel=1e-3)
    assert hoop[0] == pytest.approx(1 / 3, rel=1e-3)
    assert sound.ball_strain(limit) > limit / young  # a bar yields first


def test_a_long_wave_moves_neighbors_together():
    assert sound.spacing_change(2.9, 5.8) == pytest.approx(2)  # neighbors move oppositely
    assert sound.spacing_change(2.9, 2.9e6) == pytest.approx(2 * math.pi * 1e-6, rel=1e-9, abs=0)


@pytest.mark.parametrize("frequency", sound.MICROWAVES_HZ)
@pytest.mark.parametrize("resistivity", sound.RESISTIVITY_OHM_M)
def test_microwaves_match_the_exact_reflection(frequency, resistivity):
    # Fresnel reflection from the complex refractive index of a conductor.
    angular = 2 * math.pi * frequency
    index = np.sqrt(1 + 1j / (resistivity * sc.epsilon_0 * angular))
    absorbed = 1 - abs((1 - index) / (1 + index)) ** 2
    assert sound.absorbed_share(frequency, resistivity) == pytest.approx(absorbed, rel=0.01, abs=0)
    depth = sc.c / (angular * index.imag)
    assert sound.skin_depth(frequency, resistivity) == pytest.approx(depth, rel=1e-3, abs=0)


def test_cycle_average_matches_the_exact_result():
    # A log rate linear in strain averages to a modified Bessel function.
    slope = 180.0  # powers of ten per unit strain
    rates = {s: -100 + slope * s for s in (-0.02, 0.0, 0.02)}
    wave = sound.over_cycle(rates, 0.01)
    x = slope * 0.01 * math.log(10)
    assert wave["average_log10"] == pytest.approx(math.log10(iv(0, x)), rel=1e-9)
    assert wave["squeezed_log10"] == pytest.approx(-1.8)
    assert wave["stretched_log10"] == pytest.approx(1.8)
    weak = sound.over_cycle(rates, 1e-6)["extra_share"]
    assert weak == pytest.approx((x * 1e-4) ** 2 / 4, rel=1e-3, abs=0)
    with pytest.raises(ValueError, match="range"):
        sound.over_cycle(rates, 0.03)


def test_energy_return_by_hand():
    # One wave loses 2π/quality of its energy. A pair gains 3.65 MeV per extra fusion.
    seconds = 1 / sound.FREQUENCY_HZ
    gain = 1e-98 * 0.5 * seconds * sound.FUSION_EV / (2 * math.pi * 0.02 / sound.QUALITY)
    assert sound.energy_return(-98.0, 0.5, 0.02) == pytest.approx(math.log10(gain))


def test_archived_cell_is_compressed_in_the_model():
    # Slope of the energy between the two strained cells, as a pressure.
    cell = sound.elastic(REFINED)
    energy = {}
    for d in (json.loads(p.read_bytes()) for p in REFINED.glob("outer/k6/PdD_*/surface.json")):
        point = min(d["points"], key=lambda p: abs(p["r_a"] - d["reference_a"]))
        energy[d["strain"]] = point["energy_ha"] * sound.HA_EV
        if not d["strain"]:
            volume = d["volume_a3"]
    slope = (energy[0.02] - energy[-0.02]) / 0.04 / (3 * volume) * sound.GPA
    assert cell["model_pressure_at_rest_gpa"] == pytest.approx(-slope, rel=1e-6)
    assert 7 < -slope < 8


def test_tables_name_the_archive_they_came_from():
    rows = table("source")
    assert len(rows) == 41  # rates, required spacings and 39 surfaces
    for r in rows:
        assert hashlib.sha256((ROOT / r["file"]).read_bytes()).hexdigest() == r["sha256"]


def test_published_tables_follow_from_the_archive(rates):
    assert len(rates) == 13  # three strains each, 39 paths in all
    rows = table("rates")
    for new, old in zip(sound.rate_rows(rates, REFINED), rows, strict=True):
        assert new["path"] == old["path"]
        for key in ("log10_average_s", "log10_short_of_1_w_cm3", "log10_energy_return"):
            assert new[key] == pytest.approx(float(old[key]), abs=1e-6)
    cell = sound.elastic(REFINED)
    needed = sound.needed_spacing(ROOT / "results/required/crossings.csv")
    squeezed = sound.squeeze_rows(cell, needed)
    for new, old in zip(squeezed, table("squeeze"), strict=True):
        assert (new["case"], new["kind"]) == (old["case"], old["kind"])
        for key in ("spacing_a", "density_g_cm3"):
            assert new[key] == pytest.approx(float(old[key]), rel=1e-6)
        for key in ("pressure_gpa", "pressure_low_gpa", "pressure_high_gpa"):
            assert old[key] == "" if key not in new else new[key] == pytest.approx(float(old[key]))
    for new, old in zip(sound.wave_rows(cell), table("waves"), strict=True):
        for key in ("wavelength_m", "strongest_movement_m", "strongest_spacing_change_a"):
            assert new[key] == pytest.approx(float(old[key]), rel=1e-6, abs=0)
    for new, old in zip(sound.microwave_rows(cell, squeezed), table("microwaves"), strict=True):
        assert new == pytest.approx({k: float(v) for k, v in old.items()}, rel=1e-6, abs=0)


def test_published_microwave_conclusions():
    text = (REFINED / "README.md").read_text(encoding="utf-8")
    assert f"{sound.VIBRATION_MEV} meV in the unstrained crystal" in text
    assert sound.intensity_w_cm2(66.7e-9) == pytest.approx(1e6, rel=1e-3)  # 1 MW/cm² gives 67 Pa
    for r in ({k: float(v) for k, v in row.items()} for row in table("microwaves")):
        assert r["depth_high_m"] < 5e-6
        assert r["absorbed_high"] < 0.006
        assert r["push_difference"] < 0.002
        assert r["pair_vibrations_per_wave"] > 25
        assert r["intensity_low_w_cm2"] > 5e13


def test_published_conclusions():
    rows = table("rates")
    # Squeezing slows every path and stretching speeds it up.
    assert all(float(r["squeezed_log10"]) < 0 < float(r["stretched_log10"]) for r in rows)
    assert min(float(r["log10_short_of_1_w_cm3"]) for r in rows) > 88
    assert max(float(r["log10_energy_return"]) for r in rows) < -86
    spacing = {r["case"]: float(r["spacing_a"]) for r in table("squeeze")}
    assert spacing["giant laser pulse"] > 30 * spacing["needed, farthest"]
    # A wave that metal can carry cycle after cycle does less than either limit above.
    ringing = [r for r in rows if r["kind"] == sound.SUSTAINED]
    assert max(float(r["log10_energy_return"]) for r in ringing) < -87
    assert min(float(r["log10_short_of_1_w_cm3"]) for r in ringing) > 88.6
    assert spacing[sound.STRONGEST] > 33 * spacing["needed, farthest"]
    # The atoms move up to 0.2 mm, but each gap changes by 0.02 Å at any frequency.
    for r in table("waves"):
        assert float(r["strongest_spacing_change_a"]) == pytest.approx(0.019, abs=0.001)
