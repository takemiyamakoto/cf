"""Shock solver against exact answers, and the published shock tables."""

import csv
import math
from pathlib import Path

import numpy as np
import pytest
from scipy import constants as sc
from scipy.optimize import curve_fit

from cf.energy import cavitation as cav
from cf.energy import shock

OUT = Path(__file__).resolve().parents[1] / "results/cavitation"


def table(name):
    with (OUT / f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def cold_ball(count):
    edges = np.linspace(0, 1, count + 1)
    return edges, 4 / 3 * math.pi * np.diff(edges**3)


def test_noh_implosion_piles_up_64_times():
    # Cold gas falling inward everywhere at speed 1. Exact: density 64 inside radius t / 3.
    errors = []
    for count in (100, 200):
        edges, gas = cold_ball(count)
        speed = -np.ones(count + 1)
        speed[0] = 0
        run = shock.march(edges, speed, np.full(count, 1e-8), gas, cv=1.5, end=0.6, wall_u=-1.0)
        r = run["edges_m"]
        density = gas / (4 / 3 * math.pi * np.diff(r**3))
        middle = (r[1:] + r[:-1]) / 2
        behind = (middle > 0.05) & (middle < 0.15)
        errors.append(1 - density[behind].mean() / 64)
        assert (run["energy"] + run["work"]) / run["energy0"] == pytest.approx(1, abs=0.01)
    assert 0 < errors[1] < 0.6 * errors[0] < 0.12  # closes in on the exact answer


def test_converging_shock_speeds_up_as_guderley_found():
    # r = A (T - t)^(1 / 1.39436079) for a ratio of heat capacities of 1.4.
    edges, gas = cold_ball(400)
    speed = np.zeros(401)
    speed[-1] = -1.0
    when = np.linspace(0.5, 0.625, 400)
    run = shock.march(
        edges, speed, np.full(400, 1e-6), gas, cv=2.5, end=0.63, wall_u=-1.0, when=when
    )
    front = []
    for middle, heat, density, _ in run["snapshots"]:
        pressure = heat * density
        front.append(middle[np.flatnonzero(pressure > 0.3 * pressure.max())[0]])
    front = np.array(front)
    use = (np.arange(len(when)) < front.argmin()) & (front < 0.3) & (front > 0.03)

    def path(t, size, end, power):
        return size * np.clip(end - t, 1e-12, None) ** power

    found, _ = curve_fit(path, when[use], front[use], p0=[1, 0.625, 0.7])
    assert found[2] == pytest.approx(1 / 1.39436079, abs=0.006)


@pytest.fixture(scope="module")
def published():
    return shock.bubble_shock(shock.PUBLISHED, 60, steam_share=0.0)


def test_average_gas_matches_the_published_deuterium_bubble(published):
    # Moss and others (1995) found about 0.5 eV in this bubble.
    average = published["history"][:, 3].max()
    assert average * sc.k / sc.e == pytest.approx(0.5, abs=0.1)


def test_bubble_keeps_its_energy(published):
    miss = published["energy"] + published["work"] - published["energy0"]
    assert abs(miss) < 0.005 * abs(published["work"])


def test_wall_falls_like_the_keller_miksis_bubble(published):
    # Until the gas pushes back, both walls need the same time to halve the radius.
    start = published["start_radius_m"]
    begin, halved = (cav.moment(shock.PUBLISHED, r)["time_s"] for r in (start, start / 2))
    falling = published["history"][: published["history"][:, 1].argmin()]
    ours = np.interp(-start / 2, -falling[:, 1], falling[:, 0])
    assert ours == pytest.approx(halved - begin, rel=0.01, abs=0)


def test_published_shock_table_follows_from_the_code():
    saved = next(r for r in table("shock") if r["shells"] == "50")
    fresh, _ = shock.shock_row("1 mm bubble", shock.ONE, 50, {})
    for name, value in fresh.items():
        if name not in ("case", "energy_error"):
            assert float(saved[name]) == pytest.approx(float(value), rel=1e-3), name


def test_published_shock_conclusions():
    rows = table("shock")
    assert max(abs(float(r["energy_error"])) for r in rows) < 0.002
    one = {int(r["shells"]): r for r in rows if r["case"] == "1 mm bubble"}
    powers = [float(one[n]["log10_fusions"]) for n in (50, 100, 200, 400, 800)]
    steps = np.diff(powers)
    assert np.all(steps > 0) and np.all(np.diff(steps) < 0)  # still rising, ever more slowly
    assert powers[-1] == pytest.approx(-11.7, abs=0.05)
    hot = [
        float(r["distance_m"]) for r in table("shock_profile") if float(r["temperature_k"]) > 1e6
    ]
    assert max(hot) < 0.4e-9
