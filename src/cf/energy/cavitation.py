"""Simulated experiments: could microwaves make bubbles in heavy water that fuse deuterium?

Microwaves make a bubble, the water around it falls inward, and the gas inside heats up. The
collapse model is generous. It keeps the bubble round, condenses steam as fast as molecules
can reach the wall and spends no energy on breaking molecules or freeing electrons.
See docs/cavitation.md.
"""

from __future__ import annotations

import argparse
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass, replace
from functools import cache
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from numpy.typing import ArrayLike, NDArray
from scipy import constants as sc
from scipy.integrate import solve_ivp, trapezoid

from .. import beam, study
from ..path_figure import BLUE, GRID, INK, MUTED, ORANGE
from .fuels import DD, DT, KEV_J

BAR = 1e5
OVEN_HZ = 2.45e9
D_MASS = sc.physical_constants["deuteron mass"][0]


# Liquids


@dataclass(frozen=True)
class Liquid:
    temperature_k: float
    vapor_pa: float
    density: float
    sound_speed: float
    tension: float
    viscosity: float
    vapor_mass: float
    vibrations_k: tuple[float, float, float]  # of one vapor molecule


# Engineering ToolBox. The sound speed follows from its bulk modulus of 2.10 GPa.
HEAVY_WATER = Liquid(
    298.15,
    2750.0,
    1105.0,
    math.sqrt(2.10e9 / 1105.0),
    0.07187,
    1.25e-3,
    20.03 * sc.atomic_mass,
    (1700.0, 3840.0, 4010.0),
)
EVAPORATION_J_MOL = 41_521.0  # heavy water
# Near freezing, from the evaporation heat (Clausius-Clapeyron).
COLD_HEAVY_WATER = replace(
    HEAVY_WATER,
    temperature_k=277.15,
    vapor_pa=2750.0 * math.exp(-EVAPORATION_J_MOL / sc.R * (1 / 277.15 - 1 / 298.15)),
)
# Conditions of Supponen et al. (2017), who measured laser-made bubbles in ordinary water.
WATER = Liquid(
    294.2,
    2500.0,
    998.0,
    1485.0,
    0.0727,
    0.98e-3,
    18.015 * sc.atomic_mass,
    (2295.0, 5255.0, 5400.0),
)
MEASURED_K = (7000.0, 11500.0)
GAS_PA = 4.0  # permanent gas they inferred at the largest radius


# Fusion


def dd_reactivity(temperature_k: ArrayLike, screening_ev: float = 0.0) -> NDArray:
    """Thermal D-D reactivity in m³/s, also far below the range of the published fit.

    The Bosch-Hale S factor is smooth down to zero energy. Screening adds its energy to
    every collision before the nuclei tunnel.
    """
    t = np.atleast_1d(np.asarray(temperature_k, float))[:, None] * sc.k / KEV_J
    peak = (31.3970**2 * t**2 / 4) ** (1 / 3)
    e = peak * np.geomspace(1e-3, 40, 1200)
    s = np.add(*(np.polynomial.polynomial.polyval(e, c) for c in (beam._S_N, beam._S_P)))
    inside = e + screening_ev / 1e3
    log = -31.3970 / np.sqrt(inside) - e / t
    integrand = 1e-31 * s * np.exp(log) * e / inside
    mass = DD.reduced_mass_kev * KEV_J / sc.c**2
    out = np.sqrt(8 * KEV_J / (np.pi * mass)) * t[:, 0] ** -1.5 * trapezoid(integrand, e, axis=1)
    return out if np.ndim(temperature_k) else out[0]


# Two free electrons gain at most this much when two D atoms merge into one helium atom.
MOST_SCREENING_EV = 79.005 - 2 * 13.602


@cache
def _table(screening_ev: float) -> tuple[NDArray, NDArray]:
    t = np.geomspace(1e3, 1e8, 800)
    return np.log(t), np.log(dd_reactivity(t, screening_ev))


def fusions(state: dict, screening_ev: float = 0.0) -> float:
    """D-D fusions in one collapse. Every molecule carries two deuterons."""
    x, y = _table(screening_ev)
    rate = np.exp(np.interp(np.log(state["temperature_k"]), x, y))
    deuterons = 2 * state["molecules"]
    return float(trapezoid(deuterons**2 / (2 * state["volume_m3"]) * rate, state["time_s"]))


# Experiment 1: make a bubble

GRUNEISEN = 0.11  # ordinary water at room temperature
HEAT_J_KG_K = 4184.0
AIR_SPARKS_V_M = 3e6


def pulse_for_tension(tension_pa: float) -> dict:
    """Weakest microwave pulse whose sudden heating pulls the water this hard.

    A sudden heat density H gives a pressure of Γ H, and its reflection the same tension.
    The pulse must end before sound leaves the heated layer. That fixes the intensity at
    p c / Γ, whatever the depth of the layer and so whatever the frequency.
    """
    heat = tension_pa / GRUNEISEN
    intensity = heat * WATER.sound_speed
    return {
        "tension_mpa": tension_pa / 1e6,
        "heat_j_cm3": heat / 1e6,
        "warming_k": heat / (WATER.density * HEAT_J_KG_K),
        "absorbed_w_cm2": intensity / 1e4,
        "field_in_air_v_m": math.sqrt(2 * intensity / (sc.c * sc.epsilon_0)),
    }


def steam_cost() -> float:
    """Microwave energy to boil a bubble, divided by what its collapse gives back.

    Counts only the heat of evaporation at the normal boiling point of heavy water.
    """
    return EVAPORATION_J_MOL / (sc.R * 374.55)


# Experiment 2: let it collapse


@dataclass(frozen=True)
class Bubble:
    radius_m: float = 1e-3
    pressure_pa: float = BAR
    gas_pa: float = GAS_PA
    liquid: Liquid = HEAVY_WATER
    sticking: float = 1.0  # share of steam molecules hitting the wall that condense
    losses: bool = True  # heat conduction and steam
    gas_mass: float = 2 * D_MASS

    @property
    def energy_j(self) -> float:
        """Work the surrounding water does on the way in."""
        return 4 / 3 * math.pi * self.radius_m**3 * self.pressure_pa


HARD_CORE_M3 = 5.1e-29  # volume one molecule keeps for itself, van der Waals
# Gives air its measured heat conduction at 300 K. Deuterium conducts about twice as well, so
# real deuterium bubbles would stay cooler.
CROSS_SECTION_M2 = 2.5e-19


def _follow(bubble: Bubble, rtol: float) -> tuple:
    """Solution, time scale, gas molecules and steam molecules at the start."""
    q = bubble.liquid
    rho, c, t0, k = q.density, q.sound_speed, q.temperature_k, sc.k
    start = 4 / 3 * math.pi * bubble.radius_m**3
    gas = bubble.gas_pa * start / (k * t0)
    steam = q.vapor_pa * start / (k * t0) if bubble.losses else 0.0
    scale = 0.915 * bubble.radius_m * math.sqrt(rho / bubble.pressure_pa)
    vibrations = np.array(q.vibrations_k)
    # Without losses the gas has no internal motion either, which makes it hottest.
    cv_gas = 2.5 if bubble.losses else 1.5

    def slope(_, y):
        r, v = y[0] * bubble.radius_m, y[1] * bubble.radius_m / scale
        t, vapor = y[2] * t0, max(y[3], 0.0) * steam
        n = gas + vapor
        volume = 4 / 3 * math.pi * r**3
        free = volume - n * HARD_CORE_M3
        inside = n * k * t / free
        swept = 4 * math.pi * r * r * v
        x = vibrations / t
        share = np.exp(-x) / -np.expm1(-x)
        cv_vapor = 3 + np.sum(x * x * share * (1 + share))
        energy_vapor = 3 * t + np.sum(vibrations * share)
        heat = flow = 0.0
        if bubble.losses:
            density = n / volume
            mass = (gas * bubble.gas_mass + vapor * q.vapor_mass) / n
            speed = math.sqrt(8 * k * t / (math.pi * mass))
            diffusion = 1.2 * speed / (3 * math.sqrt(2) * density * CROSS_SECTION_M2)
            layer = min(math.sqrt(r * diffusion / (abs(v) + 1e-9)), r / math.pi)
            cp = (gas * (cv_gas + 1) + vapor * (cv_vapor + 1)) / n * k
            heat = 4 * math.pi * r * r * density * cp * diffusion * (t0 - t) / layer
            missing = q.vapor_pa - vapor / volume * k * t
            flow = 4 * math.pi * r * r * bubble.sticking * missing
            flow /= math.sqrt(2 * math.pi * q.vapor_mass * k * t0)
        carried = 4 * t0 if flow > 0 else energy_vapor + t
        cv = (gas * cv_gas + vapor * cv_vapor) * k
        warming = (heat - inside * swept + (carried - energy_vapor) * k * flow) / cv
        rise = inside * (warming / t + flow / n - (swept - flow * HARD_CORE_M3) / free)
        wall = inside - 2 * q.tension / r - 4 * q.viscosity * v / r
        wall_rise = rise + 2 * q.tension * v / r**2 + 4 * q.viscosity * v * v / r**2
        mach = v / c
        push = (1 + mach) * (wall - bubble.pressure_pa) / rho + r / (rho * c) * wall_rise
        push -= 1.5 * v * v * (1 - mach / 3)
        a = push / ((1 - mach) * r + 4 * q.viscosity / (rho * c))
        filled = flow * scale / steam if steam else 0.0
        return [y[1], a * scale**2 / bubble.radius_m, warming * scale / t0, filled]

    s = solve_ivp(
        slope,
        (0, 1.25),
        [1, 0, 1, 1],
        method="LSODA",
        rtol=rtol,
        atol=[1e-12, 1e-9, 1e-9, 1e-12],
        dense_output=True,
    )
    if not s.success:
        raise RuntimeError(s.message)
    return s, scale, gas, steam


def collapse(bubble: Bubble, rtol: float = 1e-8) -> dict:
    """Follow the first collapse from rest, uniform inside, with the Keller-Miksis equation."""
    s, scale, gas, steam = _follow(bubble, rtol)
    t0, c = bubble.liquid.temperature_k, bubble.liquid.sound_speed
    hot = np.flatnonzero(s.y[2] > 0.5 * s.y[2].max())
    first, last = max(hot[0] - 1, 0), min(hot[-1] + 1, len(s.t) - 1)
    time = np.unique(np.concatenate([np.linspace(s.t[first], s.t[last], 4001), s.t[first:last]]))
    y = s.sol(time)
    radius = y[0] * bubble.radius_m
    molecules = gas + np.maximum(y[3], 0) * steam
    return {
        "time_s": time * scale,
        "radius_m": radius,
        "volume_m3": 4 / 3 * math.pi * radius**3,
        "temperature_k": y[2] * t0,
        "molecules": molecules,
        "steam_share": 1 - gas / molecules,
        "fastest_wall_mach": -s.y[1].min() * bubble.radius_m / scale / c,
    }


def moment(bubble: Bubble, radius_m: float) -> dict:
    """The uniform bubble when it has shrunk to this radius."""
    s, scale, gas, steam = _follow(bubble, 1e-8)
    fall = s.t[: s.y[0].argmin() + 1]
    ratio = radius_m / bubble.radius_m
    low, high = 0.0, fall[-1]
    for _ in range(80):
        middle = (low + high) / 2
        low, high = (middle, high) if s.sol(middle)[0] > ratio else (low, middle)
    y = s.sol(high)
    return {
        "time_s": high * scale,
        "speed_m_s": y[1] * bubble.radius_m / scale,
        "temperature_k": y[2] * bubble.liquid.temperature_k,
        "gas": gas,
        "steam": max(y[3], 0.0) * steam,
    }


def needed_temperature(state: dict, count: float = 1.0) -> float:
    """Peak temperature that would give this many fusions with the same bubble and timing."""
    low, high = 0.0, math.log(1e8 / state["temperature_k"].max())
    for _ in range(60):
        middle = (low + high) / 2
        hotter = {**state, "temperature_k": state["temperature_k"] * math.exp(middle)}
        low, high = (middle, high) if fusions(hotter) < count else (low, middle)
    return float(state["temperature_k"].max() * math.exp(high))


BASE = Bubble()
CASES = {
    "1 mm bubble": BASE,
    "0.01 mm bubble": replace(BASE, radius_m=1e-5),
    "0.1 mm bubble": replace(BASE, radius_m=1e-4),
    "1 cm bubble": replace(BASE, radius_m=1e-2),
    "10 cm bubble": replace(BASE, radius_m=1e-1),
    "10 bar": replace(BASE, pressure_pa=10 * BAR),
    "100 bar": replace(BASE, pressure_pa=100 * BAR),
    "1000 bar": replace(BASE, pressure_pa=1000 * BAR),
    "10 times less gas": replace(BASE, gas_pa=GAS_PA / 10),
    "10 times more gas": replace(BASE, gas_pa=GAS_PA * 10),
    "100 times more gas": replace(BASE, gas_pa=GAS_PA * 100),
    "near freezing": replace(BASE, liquid=COLD_HEAVY_WATER),
    "40% of steam sticks": replace(BASE, sticking=0.4),
    "10% of steam sticks": replace(BASE, sticking=0.1),
    "favorable mix": Bubble(1e-2, 100 * BAR, GAS_PA / 10, COLD_HEAVY_WATER),
    "nothing cools the gas": replace(BASE, losses=False),
}


def collapse_row(name: str, bubble: Bubble) -> dict:
    state = collapse(bubble)
    count, screened = fusions(state), fusions(state, MOST_SCREENING_EV)
    top = state["temperature_k"].max()
    hot = state["time_s"][state["temperature_k"] > 0.8 * top]
    peak = int(state["temperature_k"].argmax())
    return {
        "case": name,
        "radius_m": bubble.radius_m,
        "pressure_bar": bubble.pressure_pa / BAR,
        "gas_pa": bubble.gas_pa,
        "water_k": bubble.liquid.temperature_k,
        "sticking": bubble.sticking,
        "losses": bubble.losses,
        "peak_k": top,
        "smallest_radius_m": state["radius_m"].min(),
        "steam_share_at_peak": state["steam_share"][peak],
        "hot_ns": (hot[-1] - hot[0]) * 1e9,
        "fastest_wall_mach": state["fastest_wall_mach"],
        "log10_fusions": math.log10(count),
        "log10_fusions_screened": math.log10(screened),
        "log10_energy_return": math.log10(count * DD.release_kev * KEV_J / bubble.energy_j),
        "one_fusion_k": needed_temperature(state),
    }


def benchmark_row(radius_m: float, difference_pa: float, sticking: float) -> dict:
    """The same model in the conditions of measured laser-made bubbles."""
    bubble = Bubble(
        radius_m,
        difference_pa + WATER.vapor_pa,
        liquid=WATER,
        sticking=sticking,
        gas_mass=28 * sc.atomic_mass,
    )
    state = collapse(bubble)
    top = state["temperature_k"].max()
    hot = state["time_s"][state["temperature_k"] > 0.8 * top]
    return {
        "radius_m": radius_m,
        "pressure_difference_pa": difference_pa,
        "sticking": sticking,
        "peak_k": top,
        "hot_ns": (hot[-1] - hot[0]) * 1e9,
        "radius_ratio": radius_m / state["radius_m"].min(),
    }


BENCHMARK = [(r, p, a) for r in (1.5e-3, 3e-3, 6e-3) for p in (2e4, 8e4) for a in (1.0, 0.4, 0.1)]


# Experiment 3: keep the microwaves on


def microwave_heating(bubble: Bubble, state: dict, field_v_m: float, frequency_hz: float) -> float:
    """Most energy in J that a microwave can feed the hot gas, whatever its conductivity.

    A small conducting ball in a field E takes at most 2π a³ ω ε E² times 3 ε / (2 (1 + 2 ε)),
    with the relative permittivity ε of water. Counts the time above half the peak temperature.
    """
    relative = 78.4  # water at rest, an upper value for microwaves
    share = 3 * relative / (2 * (1 + 2 * relative))
    power = 2 * math.pi * state["radius_m"] ** 3 * 2 * math.pi * frequency_hz
    power = power * relative * sc.epsilon_0 * field_v_m**2 * share
    return float(trapezoid(power, state["time_s"]))


# Experiment 4: a perfect collapse

DENSEST = 10 * 2 * HEAVY_WATER.density / HEAVY_WATER.vapor_mass  # ten times liquid, per m³


def perfect_collapse(energy_j: float, fuel=DD) -> dict:
    """Best energy return if every joule of the bubble heated a tiny ball of pure fuel.

    Ions and electrons share the energy. The ball stays at DENSEST until a sound wave has
    crossed its radius, with no light or heat escaping and no fuel used up.
    """
    mass, ways = (D_MASS, 2) if fuel is DD else (2.5 * sc.atomic_mass, 4)
    best = {"gain": 0.0}
    for t in np.geomspace(1, 200, 150):
        volume = energy_j / (3 * DENSEST * t * KEV_J)
        radius = (3 * volume / (4 * math.pi)) ** (1 / 3)
        held = radius / math.sqrt(10 / 3 * t * KEV_J / mass)
        count = DENSEST**2 / ways * fuel.reactivity_m3_s(t) * volume * held
        gain = count * fuel.release_kev * KEV_J / energy_j
        if gain > best["gain"]:
            best = {
                "gain": gain,
                "fusions": count,
                "temperature_kev": t,
                "ball_radius_m": radius,
                "held_s": held,
            }
    return best


# Tables


def pulse_rows() -> list[dict]:
    return [pulse_for_tension(p) for p in (1e5, 1e6, 3e7)]


def perfect_rows() -> list[dict]:
    rows = []
    for fuel in (DD, DT):
        for radius, pressure in ((1e-3, BAR), (1e-2, BAR), (1e-3, 1000 * BAR)):
            best = perfect_collapse(Bubble(radius, pressure).energy_j, fuel)
            rows.append(
                {
                    "fuel": fuel.name,
                    "radius_m": radius,
                    "pressure_bar": pressure / BAR,
                    **best,
                    "gain_with_steam_cost": best["gain"] / steam_cost(),
                    # The gain grows in step with the radius.
                    "radius_for_gain_1_m": radius / best["gain"],
                }
            )
    return rows


def heating_rows() -> list[dict]:
    state = collapse(BASE)
    field = AIR_SPARKS_V_M / 78.4**0.25  # the same power flow, inside water
    peak = int(state["temperature_k"].argmax())
    gas_heat = 2.5 * state["molecules"][peak] * sc.k * state["temperature_k"][peak]
    rows = []
    for f in (OVEN_HZ, 3e11):
        fed = microwave_heating(BASE, state, field, f)
        rows.append(
            {
                "frequency_hz": f,
                "field_in_water_v_m": field,
                "energy_j": fed,
                "share_of_gas_heat": fed / gas_heat,
                "share_of_bubble_energy": fed / BASE.energy_j,
            }
        )
    return rows


# Figure


def render(rows: list[dict], path: Path) -> None:
    by_case = {r["case"]: r for r in rows}
    simulated = (
        ("Simulated\n1 mm bubble", by_case["1 mm bubble"]),
        ("Simulated,\nfavorable mix", by_case["favorable mix"]),
        ("Simulated, nothing\ncools the gas", by_case["nothing cools the gas"]),
    )
    names = ["Measured,\nlaser-made bubbles", *(n for n, _ in simulated)]
    names.append("Needed for one fusion\nin a 1 mm bubble")
    needed = by_case["1 mm bubble"]["one_fusion_k"]
    style = {"font.family": "DejaVu Sans", "text.color": INK, "axes.spines.top": False}
    style |= {"axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": GRID}
    with mpl.rc_context(style):
        fig = Figure(figsize=(12.6, 6.0), facecolor="white")
        title = "Evenly heated bubbles do not get hot enough"
        fig.text(0.035, 0.92, title, size=19, weight="bold")
        fig.text(
            0.035,
            0.868,
            "Even if nothing cooled the gas, only about one collapse in "
            f"{10 ** -simulated[2][1]['log10_fusions'] / 1e6:.0f} million would fuse one pair.",
            size=11.5,
            color=MUTED,
        )
        ax = fig.add_axes([0.2, 0.14, 0.34, 0.6])
        ax.set_title("Hottest moment (kelvin)", size=11.5, loc="left", pad=14)
        ax.plot(MEASURED_K, (0, 0), color=INK, lw=8, solid_capstyle="round", zorder=3)
        label = {"textcoords": "offset points", "va": "center", "size": 11}
        ax.annotate("7,000–11,500", (MEASURED_K[1], 0), xytext=(14, 0), **label)
        ax2 = fig.add_axes([0.6, 0.14, 0.36, 0.6])
        ax2.set_title("Fusions in one collapse", size=11.5, loc="left", pad=14)
        ax2.annotate("no deuterium in the water", (-66, 0), xytext=(0, 0), **label, color=MUTED)
        dot = {"ms": 11, "mec": "white", "mew": 1.5, "zorder": 3}
        for y, (_, r) in enumerate(simulated, 1):
            ax.plot(r["peak_k"], y, "o", color=BLUE, **dot)
            left = r["peak_k"] > 5e5
            ax.annotate(
                f"{round(r['peak_k'], 1 - int(math.log10(r['peak_k']))):,.0f}",
                (r["peak_k"], y),
                xytext=(-13 if left else 13, 0),
                ha="right" if left else "left",
                **label,
            )
            power = r["log10_fusions"]
            ax2.plot(power, y, "o", color=BLUE, **dot)
            text = f"1 in $10^{{{-power:.0f}}}$"
            if power > -9:
                text = f"1 in {10**-power / 1e6:.0f} million"
            left = power > -30
            ax2.annotate(
                text,
                (power, y),
                xytext=(-13 if left else 13, 0),
                ha="right" if left else "left",
                **label,
            )
        ax.plot(needed, 4, "o", color=ORANGE, **dot)
        ax.annotate(
            f"{needed / 1e6:.1f} million", (needed, 4), xytext=(-13, 0), ha="right", **label
        )
        ax2.plot(0, 4, "o", color=ORANGE, **dot)
        ax2.annotate("1", (0, 4), xytext=(-13, 0), ha="right", **label)
        ax.set_xscale("log")
        ax.set_xlim(4e3, 6e6)
        ax.set_xticks([1e4, 1e5, 1e6], ["10,000", "100,000", "1 million"], color=MUTED)
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_yticks(range(5), names, color=INK, size=10.5)
        ax2.set_xlim(-67, 4)
        powers = [-60, -40, -20, 0]
        ax2.set_xticks(powers, [f"$10^{{{x}}}$" if x else "1" for x in powers], color=MUTED)
        ax2.set_yticks(range(5), [""] * 5)
        for a in (ax, ax2):
            a.set_ylim(4.5, -0.5)
            a.set_xlabel("Logarithmic scale", color=MUTED, labelpad=8)
            a.set_axisbelow(True)
            a.grid(axis="x", color=GRID, lw=0.8)
            a.tick_params(length=0, pad=8)
        source = "Measured: Supponen et al. (2017), ordinary water. Simulated: heavy water."
        fig.text(0.965, 0.022, source, size=9, color=MUTED, ha="right")
        fig.savefig(path, dpi=165)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m cf.energy.cavitation", description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/cavitation"))
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        benchmark = pool.map(benchmark_row, *zip(*BENCHMARK, strict=True))
        collapses = list(pool.map(collapse_row, CASES.keys(), CASES.values()))
        study.save_csv(args.out / "benchmark.csv", list(benchmark))
    study.save_csv(args.out / "collapse.csv", collapses)
    study.save_csv(args.out / "pulses.csv", pulse_rows())
    study.save_csv(args.out / "heating.csv", heating_rows())
    study.save_csv(args.out / "perfect.csv", perfect_rows())
    render(collapses, args.out / "cavitation.png")


if __name__ == "__main__":
    main()
