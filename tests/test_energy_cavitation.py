"""Bubble collapse, its fusion yield and the published cavitation tables."""

import csv
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc

from cf.energy import cavitation as cav
from cf.energy.fuels import DD, KEV_J

OUT = Path(__file__).resolve().parents[1] / "results/cavitation"
# Water that cannot carry sound away, stick or drag, so the energy balance is exact.
IDEAL = replace(cav.HEAVY_WATER, sound_speed=1e9, tension=0.0, viscosity=0.0)


def table(name):
    with (OUT / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


@pytest.fixture(scope="module")
def base():
    return cav.collapse(cav.BASE)


@pytest.mark.parametrize("kev", (2.0, 5.0, 20.0))
def test_reactivity_matches_the_project_where_both_apply(kev):
    ours = cav.dd_reactivity(kev * KEV_J / sc.k)
    assert ours == pytest.approx(DD.reactivity_m3_s(kev), rel=1e-4, abs=0)


def test_cold_reactivity_matches_the_gamow_formula():
    # Saddle point of exp(-31.397 / sqrt(E) - E / T), with the S factor at that energy.
    t = 1.0e4 * sc.k / KEV_J
    peak = (31.3970 * t / 2) ** (2 / 3)
    s = 1e-31 * (5.3701e4 + 5.5576e4 + (330.27 + 210.54) * peak)
    mass = DD.reduced_mass_kev * KEV_J / sc.c**2
    width = 4 * math.sqrt(peak * t / 3)
    expected = math.sqrt(8 * KEV_J / (math.pi * mass)) * t**-1.5 * s * math.exp(-3 * peak / t)
    expected *= width * math.sqrt(math.pi) / 2
    assert cav.dd_reactivity(1.0e4) == pytest.approx(expected, rel=0.01, abs=0)
    screened = cav.dd_reactivity(1.0e4, 1.0) / cav.dd_reactivity(1.0e4)
    assert screened == pytest.approx(math.exp(1e-3 / t), rel=0.03)  # weak screening


def test_empty_bubble_closes_in_the_rayleigh_time():
    bubble = cav.Bubble(gas_pa=1.0, liquid=IDEAL, losses=False)
    state = cav.collapse(bubble)
    closed = state["time_s"][state["radius_m"].argmin()]
    rayleigh = 0.91468 * bubble.radius_m * math.sqrt(IDEAL.density / bubble.pressure_pa)
    assert closed == pytest.approx(rayleigh, rel=2e-3, abs=0)


def test_lossless_collapse_keeps_its_energy_and_follows_the_adiabat():
    bubble = cav.Bubble(gas_pa=1000.0, liquid=IDEAL, losses=False)
    state = cav.collapse(bubble)
    i = state["radius_m"].argmin()
    start = 4 / 3 * math.pi * bubble.radius_m**3
    n, hot = state["molecules"][i], state["temperature_k"][i]
    gained = 1.5 * n * sc.k * (hot - IDEAL.temperature_k)
    assert gained == pytest.approx(bubble.pressure_pa * (start - state["volume_m3"][i]), rel=1e-3)
    core = n * cav.HARD_CORE_M3
    squeezed = (start - core) / (state["volume_m3"][i] - core)
    assert hot == pytest.approx(IDEAL.temperature_k * squeezed ** (2 / 3), rel=1e-4)


def test_model_brackets_measured_bubbles():
    # Laser-made bubbles measured 7,000 to 11,500 K. The version used here runs hotter.
    peaks = {}
    for r in table("benchmark"):
        peaks.setdefault(float(r["sticking"]), []).append(float(r["peak_k"]))
    assert max(peaks[0.1]) < cav.MEASURED_K[0]
    assert min(peaks[1.0]) > cav.MEASURED_K[1]
    assert cav.BASE.sticking == 1.0
    row = cav.benchmark_row(1.5e-3, 2e4, 1.0)
    assert row["peak_k"] == pytest.approx(float(table("benchmark")[0]["peak_k"]), rel=1e-3)


def test_smaller_steps_change_nothing(base):
    finer = cav.collapse(cav.BASE, rtol=1e-10)
    assert cav.fusions(finer) == pytest.approx(cav.fusions(base), rel=0.02, abs=0)


def test_pulse_by_hand():
    pulse = cav.pulse_for_tension(1e6)
    # A layer of any depth: the energy soaked up before sound crosses it.
    depth = 0.01
    seconds = depth / cav.WATER.sound_speed
    pressure = cav.GRUNEISEN * pulse["absorbed_w_cm2"] * 1e4 * seconds / depth
    assert pressure == pytest.approx(1e6)


def test_microwave_heating_is_the_most_a_small_ball_can_take():
    # Scan the conductivity of a small ball in a field instead of trusting the maximum.
    water, angular = 78.4, 2 * math.pi * cav.OVEN_HZ
    ball = 1 + 1j * np.geomspace(1e-3, 1e8, 20001) / (angular * sc.epsilon_0)
    share = ((ball - water) / (ball + 2 * water)).imag.max()
    state = {"radius_m": np.full(2, 1e-5), "time_s": np.array([0.0, 1e-9])}
    expected = 2 * math.pi * 1e-15 * angular * water * sc.epsilon_0 * 1e12 * share * 1e-9
    heat = cav.microwave_heating(cav.BASE, state, 1e6, cav.OVEN_HZ)
    assert heat == pytest.approx(expected, rel=1e-4, abs=0)


def test_perfect_collapse_by_hand():
    best = cav.perfect_collapse(1e-3)
    t = best["temperature_kev"] * KEV_J
    volume = 4 / 3 * math.pi * best["ball_radius_m"] ** 3
    assert 3 * cav.DENSEST * volume * t == pytest.approx(1e-3)
    rate = cav.DENSEST**2 / 2 * DD.reactivity_m3_s(best["temperature_kev"])
    assert best["fusions"] == pytest.approx(rate * volume * best["held_s"])
    assert best["gain"] == pytest.approx(best["fusions"] * 3.65e6 * sc.e / 1e-3)
    assert cav.perfect_collapse(8e-3)["gain"] == pytest.approx(2 * best["gain"])


def test_published_tables_follow_from_the_code():
    rows = {r["case"]: r for r in table("collapse")}
    assert list(rows) == list(cav.CASES)
    for name in ("1 mm bubble", "favorable mix", "nothing cools the gas"):
        new = cav.collapse_row(name, cav.CASES[name])
        for key in ("peak_k", "one_fusion_k", "smallest_radius_m"):
            assert new[key] == pytest.approx(float(rows[name][key]), rel=1e-3, abs=0)
        for key in ("log10_fusions", "log10_fusions_screened", "log10_energy_return"):
            assert new[key] == pytest.approx(float(rows[name][key]), abs=0.02)
    for name, made in (("pulses", cav.pulse_rows()), ("perfect", cav.perfect_rows())):
        for new, old in zip(made, table(name), strict=True):
            for key, value in new.items():
                same = value if isinstance(value, str) else pytest.approx(value, rel=1e-6, abs=0)
                assert (old[key] if isinstance(value, str) else float(old[key])) == same
    for new, old in zip(cav.heating_rows(), table("heating"), strict=True):
        assert new["energy_j"] == pytest.approx(float(old["energy_j"]), rel=1e-2, abs=0)


def test_published_conclusions():
    rows = {
        r["case"]: {k: float(r[k]) for k in r if k[:3] in ("log", "pea", "one")}
        for r in table("collapse")
    }
    real = {n: r for n, r in rows.items() if n != "nothing cools the gas"}
    assert max(r["peak_k"] for r in real.values()) < 2e5
    assert max(r["log10_fusions"] for r in real.values()) < -16
    assert max(r["log10_fusions_screened"] for r in real.values()) < -14
    assert rows["1 mm bubble"]["log10_fusions_screened"] < -43
    assert max(r["log10_fusions"] for r in rows.values()) < -6
    assert max(float(r["share_of_gas_heat"]) for r in table("heating")) < 0.002
    assert max(float(r["gain"]) for r in table("perfect")) < 0.04
