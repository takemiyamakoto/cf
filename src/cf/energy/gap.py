"""How far each route to fusion energy is from returning the energy supplied.

Energies are centre of mass in keV unless a name says lab. A gain is fusion
energy divided by energy supplied, so break-even is 1. See docs/breakeven.md
for the derivations and for which results are limits.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from numpy.typing import ArrayLike, NDArray
from scipy import constants as sc
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

from .. import (
    approach,
    beam,
    crystals,
    dynamics,
    inner,
    molecule,
    nonlinear,
    pair,
    refined_pw,
    study,
)
from ..path_figure import BLUE, GRID, INK, MUTED, ORANGE
from ..refined_replay import LARGEST
from .fuels import DD, DHE3, DT, KEV_J, Fuel

_HBARC = sc.hbar * sc.c / KEV_J  # keV m
_D_U = sc.physical_constants["deuteron mass in u"][0]
_GAMOW = {"D-D": 31.3970, "D-T": 34.3827}  # sqrt(keV), Bosch & Hale (1992)

_GREEN = "#00A37F"  # the shared green is too close to the shared blue for one chart

# Published inputs. docs/breakeven.md links each source.
SCREENING_KEV = 0.8  # upper end of the values reported for D-D in solids
NEUTRON_LIMIT_S = 3.6e-24  # D(d,n) per pair, 98% confidence, Cannizzaro et al. (1992)
MUON_FUSIONS, MUON_FUSIONS_ERROR = 150.0, math.hypot(4, 20)  # Jones et al. (1986)
MUON_COST_KEV = 5e6  # Eliezer & Henis (1994)
NIF_YIELD_MJ, NIF_LASER_MJ = 8.6, 2.08  # shot of 7 April 2025


# One encounter between two free nuclei


def summed_transmission(fuel: Fuel, energy_kev: ArrayLike) -> NDArray:
    """sigma k²/pi, the reaction probability summed over all partial waves."""
    e = np.asarray(energy_kev, dtype=float)
    return fuel.cross_section_m2(e) * 2 * fuel.reduced_mass_kev * e / (math.pi * _HBARC**2)


def _spin_factor(fuel: Fuel, spins: str) -> float:
    """Largest reaction probability per unit of summed_transmission.

    Random spins allow 1, or 1/2 for identical nuclei. A chosen spin state
    allows (2a+1)(2b+1)/(2J+1) at the lowest total J, again halved for D-D.
    """
    identical = fuel.projectile == fuel.target
    if spins == "random":
        return 0.5 if identical else 1.0
    if spins != "any":
        raise ValueError("spins must be 'random' or 'any'")
    states = {"deuteron": 3, "triton": 2, "helion": 2}
    n = states[fuel.projectile] * states[fuel.target]
    lowest = 2 if n % 2 == 0 else 1  # 2J+1 for J = 1/2 or 0
    return n / lowest / (2 if identical else 1)


def encounter_limit(fuel: Fuel, energy_kev: ArrayLike, spins: str = "random") -> NDArray:
    """Upper limit on the gain of one encounter that costs its full energy.

    The limit holds for every geometry, including perfect aim. It assumes free
    nuclei and takes the cross section from the published fit.
    """
    e = np.asarray(energy_kev, dtype=float)
    probability = np.minimum(1, _spin_factor(fuel, spins) * summed_transmission(fuel, e))
    return fuel.release_kev / e * probability


@dataclass(frozen=True)
class Peak:
    """Largest limit over the fitted energies and where it first reaches 1."""

    gain: float
    energy_kev: float
    crossing_kev: float | None


def encounter_peak(fuel: Fuel, spins: str = "random") -> Peak:
    grid = np.geomspace(*fuel.limits_kev, 20_000)
    gain = encounter_limit(fuel, grid, spins)
    i = int(np.argmax(gain))
    above = np.flatnonzero(gain >= 1)
    crossing = None
    if len(above):
        low, high = grid[above[0] - 1], grid[above[0]]
        crossing = brentq(lambda e: float(encounter_limit(fuel, e, spins)) - 1, low, high)
    return Peak(float(gain[i]), float(grid[i]), crossing)


# A deuteron beam stopping in cold, pure deuterium or tritium


def stopping_j_m2(energy_kev_u: ArrayLike) -> NDArray:
    """Electronic stopping per hydrogen atom for a singly charged ion.

    ICRU 49 form of the Andersen-Ziegler fit, with energy in keV per atomic
    mass unit. The deuteron and proton values agree at equal speed.
    """
    e = np.asarray(energy_kev_u, dtype=float)
    x = np.maximum(e, 10.0)
    low = 1.440 * x**0.45
    high = 242.6 / x * np.log(1 + 1.2e4 / x + 0.1159 * x)
    # The fit gives 1e-15 eV cm² per atom, proportional to speed below 10 keV/u.
    return low * high / (low + high) * np.sqrt(e / x) * 1e-19 * sc.e


def cold_target(
    fuel: Fuel, lab_kev: float, *, screening_kev: float = 0.0, points: int = 20_000
) -> tuple[NDArray, NDArray]:
    """Gain against deuteron lab energy up to lab_kev, for a thick target.

    Stops only on electrons of the fuel itself. Collisions below the lower
    limit of the cross-section fit are left out.
    """
    first, last = (e / fuel.cm_fraction for e in fuel.limits_kev)
    if not first < lab_kev <= last * (1 + 1e-12):
        raise ValueError(f"lab energy must be in ({first:g}, {last:g}] keV")
    if not (math.isfinite(screening_kev) and screening_kev >= 0):
        raise ValueError("screening must be finite and nonnegative")
    lab = np.geomspace(first, min(lab_kev, last), points)
    cm = np.clip(lab * fuel.cm_fraction, *fuel.limits_kev)
    enhanced = np.exp(_GAMOW[fuel.name] * (cm**-0.5 - (cm + screening_kev) ** -0.5))
    probability_per_kev = fuel.cross_section_m2(cm) * enhanced * KEV_J / stopping_j_m2(lab / _D_U)
    # Integrate dE = E d(ln E).
    reacted = cumulative_trapezoid(probability_per_kev * lab, np.log(lab), initial=0)
    return lab, fuel.release_kev * reacted / lab


def cold_target_gain(fuel: Fuel, lab_kev: float, **options) -> float:
    return float(cold_target(fuel, lab_kev, **options)[1][-1])


def best_cold_target(fuel: Fuel, **options) -> tuple[float, float]:
    """Best gain and lab energy within the fitted cross sections."""
    lab, gain = cold_target(fuel, fuel.limits_kev[1] / fuel.cm_fraction, **options)
    i = int(np.argmax(gain))
    return float(gain[i]), float(lab[i])


# A bound pair with no drive


def scaled_molecule(mass_ratio: float, *, dx_a: float = 0.001) -> tuple[float, float]:
    """Log10 rate in s^-1 and mean separation in Å of D2 with heavier electrons.

    Fixed nuclei with electrons m times heavier have the D2 curve with lengths
    divided by m and energies multiplied by m. The deuteron mass is unchanged.
    """
    m = float(mass_ratio)
    if not 1 <= m <= 30:
        raise ValueError("mass ratio must be in [1, 30]")

    def potential(x):
        return m * molecule.potential_ev(np.minimum(np.asarray(x) * m, 60.0))

    s = pair._states(potential, 0.74 / m, 0.38 * m**1.5, 1, dx_a / m**0.75)
    return float(s.log10_rates[0]), float(s.dx_a * (s.psi[0] ** 2 @ s.x_a))


def mass_ratio_for_rate(rate_s: float) -> float:
    target = math.log10(rate_s)
    return brentq(lambda m: scaled_molecule(m)[0] - target, 1, 30, xtol=1e-4)


def pair_density_cm3(crystal: str = "PdD") -> float:
    """Pairs per cm³ with each deuteron counted in exactly one pair."""
    return crystals.catalog()[crystal].density_d_m3 / 2 * 1e-6


def pair_rate_for_power(w_cm3: float, pairs_cm3: float) -> float:
    return w_cm3 / (pairs_cm3 * DD.release_kev * KEV_J)


def nearest_pair_a() -> tuple[float, str]:
    """Shortest D-D distance among the unstrained reference crystals."""
    return min((crystals.shells(c)[0].distance_a, n) for n, c in crystals.catalog().items())


# The driven crystal


def _read(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def crystal_result(root: Path) -> dict:
    """Best archived pulse, its undriven rate and the conditional ceiling."""
    best = max(
        (r for r in _read(root / "leaders.csv") if r["selection"] == "latest"),
        key=lambda r: float(r["gain"]),
    )
    key = ("path", "mesh", "quadrature")
    thermal = [
        10.0 ** float(r["log10_rate_s"])
        for r in _read(root / "thermal.csv")
        if all(r[k] == best[k] for k in key)
        and float(r["temperature_k"]) == dynamics.Drive().temperature_k
        and r["case"] == LARGEST
    ]
    if len(thermal) != 1:
        raise ValueError("expected one undriven rate for the best pulse")
    ceilings = _read(root / "ceilings.csv")
    mesh = max(int(r["mesh"]) for r in ceilings)
    return {
        "material": best["material"],
        "path": best["path"],
        "gain": float(best["gain"]),
        "rate_s": float(best["rate_s"]),
        "thermal_rate_s": thermal[0],
        "work_ev": float(best["positive_work_ev"]),
        "output_ev": float(best["output_ev"]),
        "duration_s": float(best["duration_fs"]) * 1e-15,
        "ceiling": max(float(r["gain_ceiling"]) for r in ceilings if int(r["mesh"]) == mesh),
    }


@dataclass(frozen=True)
class Run:
    """One pulse pair of the contact-rate model on the 6³ momentum mesh."""

    path: str
    coupling: float = 0.04
    cycles: int = 3
    levels: int = 40
    damped: bool = True
    steps: int = 80

    @property
    def label(self) -> str:
        loss = "" if self.damped else ", no relaxation or dephasing"
        return (
            f"{self.path}, coupling {self.coupling:g}, {self.cycles} cycles per pulse, "
            f"{self.levels} levels{loss}"
        )


PDD, TID = "PdD_+0.0200_4-5", "TiD2_v2_1_+0.0200_8-9"
RUNS = (
    Run(PDD),
    Run(PDD, 0.004),
    Run(PDD, 0.0004),
    Run(PDD, 0.25),
    Run(PDD, 0.25, 20),
    Run(PDD, 0.25, 20, damped=False),
    Run(TID),
    Run(TID, 0.004),
    Run(TID, 0.0004),
    Run(TID, 0.25),
    Run(TID, 0.25, 20),
    Run(TID, 0.25, 20, 64),
    Run(TID, 0.25, 20, 128, steps=120),
    Run(TID, 0.25, 40, 128, steps=120),
    Run(TID, 0.25, 20, 40, damped=False),
    Run(TID, 0.25, 20, 64, damped=False),
)


def surface(root: Path, path: str) -> inner.Surface:
    """Potential of one archived path on its finest grids."""
    task = next(t for t in approach.paths() if t[0] == path)
    record = refined_pw.verify(task, 6, root / "outer")
    curve = json.loads((root / "inner/finest/periodic" / f"{path}.json").read_bytes())
    return inner.Surface(dict(record, inner=curve))


def spectrum(root: Path, path: str, levels: int = 40) -> pair.Spectrum:
    return nonlinear.spectrum(surface(root, path), nonlinear.Mesh(levels=levels))[0]


def drive(levels: pair.Spectrum, run: Run) -> dict:
    never = {} if run.damped else {"relaxation_fs": 1e9, "dephasing_fs": 1e9}
    settings = dynamics.Drive(
        coupling=run.coupling, cycles=run.cycles, steps_per_cycle=run.steps, **never
    )
    r = dynamics.propagate(levels, settings).summary()
    thermal = pair.thermal_log10_rate(levels, settings.temperature_k)
    return {
        "gain": 10.0 ** r["log10_gain"],
        "work_ev": r["positive_work_ev"],
        "mean_rate_s": 10.0 ** r["log10_events"] / (r["duration_fs"] * 1e-15),
        "thermal_rate_s": 10.0**thermal,
        "top_level_share": r["max_edge_contact_fraction"],
    }


def _sweep(job: tuple[Path, tuple[Run, ...]]) -> list[tuple[Run, dict]]:
    root, runs = job
    levels = spectrum(root, runs[0].path, runs[0].levels)
    return [(run, drive(levels, run)) for run in runs]


def sweep(root: Path, jobs: int = 1) -> list[tuple[Run, dict]]:
    groups = {}
    for run in RUNS:
        groups.setdefault((run.path, run.levels), []).append(run)
    work = [(root, tuple(runs)) for runs in groups.values()]
    if jobs == 1:
        done = map(_sweep, work)
        found = {run: result for group in done for run, result in group}
    else:
        with ProcessPoolExecutor(jobs) as pool:
            found = {run: result for group in pool.map(_sweep, work) for run, result in group}
    return [(run, found[run]) for run in RUNS]


# Report


@dataclass(frozen=True)
class Entry:
    """One number. evidence says how it is known, source where it comes from."""

    id: str
    quantity: str
    value: float
    unit: str
    evidence: str
    source: str
    conditions: str


MEASURED = "measured"
INFERRED = "inferred from a measurement"
CALCULATED = "calculated"
LIMIT = "limit"
CONDITIONAL = "conditional limit"
ASSUMED = "assumed"
_NIF = (
    "https://annual.llnl.gov/sites/annual/files/2026-02/"
    "llnlannual25-3-national-ignition-facility.pdf"
)
_FREE = "free nuclei, Bosch-Hale cross section, full collision energy charged"


def _encounters():
    for name, fuel in (("dt", DT), ("dd", DD)):
        for spins in ("random", "any"):
            peak = encounter_peak(fuel, spins)
            what = f"{fuel.name}, one encounter, {spins} spins"
            place = f"{_FREE}, at {peak.energy_kev:.4g} keV"
            source = "gap.encounter_peak"
            yield Entry(
                f"{name}_{spins}_peak", f"{what}: largest gain", peak.gain, "", LIMIT, source, place
            )
            if peak.crossing_kev:
                yield Entry(
                    f"{name}_{spins}_crossing",
                    f"{what}: lowest energy where the limit reaches 1",
                    peak.crossing_kev,
                    "keV",
                    LIMIT,
                    source,
                    _FREE,
                )


def _targets():
    pure = "deuteron beam, thick cold target, no other atoms, electronic stopping only"
    source = "gap.cold_target"
    for name, fuel in (("dd", DD), ("dt", DT)):
        for tag, ue in (("", 0.0), ("_screened", SCREENING_KEV)):
            extra = f", {ue * 1e3:g} eV screening" if ue else ""
            gain, lab = best_cold_target(fuel, screening_kev=ue)
            end = lab > 0.999 * fuel.limits_kev[1] / fuel.cm_fraction
            place = f"{pure}{extra}, {lab:.4g} keV lab" + (", end of fit" if end else "")
            yield Entry(
                f"{name}_target{tag}_best",
                f"{fuel.name} cold target: best gain",
                gain,
                "",
                CALCULATED,
                source,
                place,
            )
            for lab in (10.0, 30.0, 100.0) + ((3500.0,) if fuel is DD else ()):
                yield Entry(
                    f"{name}_target{tag}_{lab:g}kev",
                    f"{fuel.name} cold target: gain at {lab:g} keV lab",
                    cold_target_gain(fuel, lab, screening_kev=ue),
                    "",
                    CALCULATED,
                    source,
                    pure + extra,
                )
    chain = (2 * DD.release_kev + DT.release_kev + DHE3.release_kev) / (2 * DD.release_kev)
    yield Entry(
        "dd_full_burn_factor",
        "Energy ratio if D-D also burned all its tritium and helium-3",
        chain,
        "",
        CALCULATED,
        "cf.energy.fuels",
        "equal D-D branches, every product nucleus reacts",
    )


def _pairs():
    density = pair_density_cm3()
    need = pair_rate_for_power(1.0, density)
    total = 2 * NEUTRON_LIMIT_S
    distance, name = nearest_pair_a()
    scaled = "D2 curve scaled to heavier electrons, contact rate, one pair per two D"
    yield Entry(
        "passive_rate",
        "Pair rate for 1 W/cm³ with no drive",
        need,
        "1/s",
        CALCULATED,
        "gap.pair_rate_for_power",
        f"{density:.3g} pairs/cm³ in PdD, each deuteron in one pair, 3.65 MeV per fusion",
    )
    yield Entry(
        "neutron_limit",
        "Palladium pair rate, D(d,n) branch",
        NEUTRON_LIMIT_S,
        "1/s",
        MEASURED,
        "https://www.ans.org/pubs/journals/fst/article-29709/",
        "upper limit, 98% confidence, electrolytically charged Pd",
    )
    yield Entry(
        "neutron_limit_power",
        "Power density at the measured limit",
        total / need,
        "W/cm³",
        INFERRED,
        "gap.pair_rate_for_power",
        "equal D-D branches and the passive_rate pair density assumed",
    )
    for tag, rate in (("free", None), ("limit", total), ("passive", need)):
        m = mass_ratio_for_rate(rate) if rate else 1.0
        log_rate, separation = scaled_molecule(m)
        for part, value, unit in (
            ("mass", m, "electron masses"),
            ("separation", separation, "Å"),
            ("rate", 10.0**log_rate, "1/s"),
        ):
            what = {"free": "D2 molecule", "limit": "Pair at the measured limit"}.get(
                tag, "Pair at 1 W/cm³"
            )
            yield Entry(
                f"pair_{tag}_{part}",
                f"{what}: {part}",
                value,
                unit,
                CALCULATED,
                "gap.scaled_molecule",
                scaled,
            )
    yield Entry(
        "crystal_nearest_pair",
        "Shortest D-D distance in the reference crystals",
        distance,
        "Å",
        CALCULATED,
        "gap.nearest_pair_a",
        f"{name}, unstrained lattice sites",
    )


def _crystal(root, runs):
    r = crystal_result(root)
    source, where = "results/refined/leaders.csv", f"{r['path']}, 6³ mesh, six reaction channels"
    fusion_ev = r["output_ev"] / (r["rate_s"] * r["duration_s"])
    density = pair_density_cm3(r["material"])
    rows = (
        ("gain", "best gain", r["gain"], ""),
        ("work", "drive work per pair", r["work_ev"], "eV"),
        ("rate", "mean fusion rate per pair", r["rate_s"], "1/s"),
        ("needed_rate", "pair rate for gain 1", r["rate_s"] / r["gain"], "1/s"),
        ("needed_probability", "fusions per pulse for gain 1", r["work_ev"] / fusion_ev, ""),
        ("probability", "fusions per pulse", r["output_ev"] / fusion_ev, ""),
        (
            "drive_share",
            "share of fusions due to the drive",
            1 - r["thermal_rate_s"] / r["rate_s"],
            "",
        ),
        ("power", "fusion power density", r["rate_s"] * fusion_ev * sc.e * density, "W/cm³"),
    )
    for tag, what, value, unit in rows:
        yield Entry(
            f"crystal_{tag}",
            f"Driven crystal: {what}",
            value,
            unit,
            CALCULATED,
            source,
            where + (", each deuteron in one pair" if tag == "power" else ""),
        )
    yield Entry(
        "crystal_ceiling",
        "Driven crystal: ceiling for any nuclear behaviour inside 50 fm",
        r["ceiling"],
        "",
        CONDITIONAL,
        "results/refined/ceilings.csv",
        "tested potentials and drives, latest grids, 4.5 MeV per event",
    )
    for path in dict.fromkeys(run.path for run, _ in runs):
        yield Entry(
            f"sweep_wall_{path.split('_')[0]}",
            "Largest stretch energy computed for the potential",
            surface(root, path).exterior.vout,
            "eV",
            CALCULATED,
            "gap.surface",
            f"{path}, a smooth wall continues the potential above this",
        )
    for i, (run, x) in enumerate(runs, 1):
        for part, value, unit in (
            ("gain", x["gain"], ""),
            ("work", x["work_ev"], "eV"),
            ("rate", x["mean_rate_s"], "1/s"),
            ("undriven_rate", x["thermal_rate_s"], "1/s"),
            ("top_level_share", x["top_level_share"], ""),
        ):
            yield Entry(
                f"sweep_{i:02d}_{part}",
                f"Drive sweep: {part.replace('_', ' ')}",
                value,
                unit,
                CALCULATED,
                "gap.sweep",
                f"{run.label}, contact rate, 300 K",
            )


def _references():
    audit = beam.benchmark()
    yield Entry(
        "beam_gain",
        "2025 palladium beam experiment: gain",
        audit["gain"],
        "",
        INFERRED,
        "cf.beam.benchmark, docs/beam.md",
        "15 W beam input only, both branches inferred from neutrons",
    )
    yield Entry(
        "muon_gain",
        "Muon catalysis in D-T: gain",
        MUON_FUSIONS * DT.release_kev / MUON_COST_KEV,
        "",
        INFERRED,
        "https://www.osti.gov/biblio/5934980, https://www.osti.gov/biblio/105359",
        "150 fusions per muon measured, 5 GeV per muon assumed",
    )
    yield Entry(
        "muon_needed",
        "Fusions per muon for gain 1",
        MUON_COST_KEV / DT.release_kev,
        "",
        CALCULATED,
        "https://www.osti.gov/biblio/105359",
        "5 GeV per muon assumed",
    )
    yield Entry(
        "nif_gain",
        "National Ignition Facility: target gain",
        NIF_YIELD_MJ / NIF_LASER_MJ,
        "",
        MEASURED,
        _NIF,
        "8.6 MJ from 2.08 MJ of laser light, electricity for the laser left out",
    )


def entries(root: Path, jobs: int = 1) -> list[Entry]:
    return [
        *_encounters(),
        *_targets(),
        *_pairs(),
        *_crystal(root, sweep(root, jobs)),
        *_references(),
    ]


def _number(x: float) -> str:
    if 0.01 <= x < 1e4:
        return f"{x:.2g}" if x < 100 else f"{x:.0f}"
    a, b = f"{x:.1e}".split("e")
    return "$" + rf"{a}\times10^{{{int(b)}}}$"


def chart_rows(table: list[Entry]) -> list[tuple[str, float, str]]:
    e = {x.id: x for x in table}
    hardest = max(
        x.value
        for x in table
        if x.id.startswith("sweep") and "coupling 0.25" in x.conditions and x.id.endswith("_gain")
    )
    return [
        ("Driven crystal, best standard pulse", e["crystal_gain"].value, "model"),
        ("Driven crystal, hardest drive tried", hardest, "model"),
        ("Driven crystal, limit for tested pulses", e["crystal_ceiling"].value, "limit"),
        ("Deuteron beam into palladium, 2025", e["beam_gain"].value, "data"),
        ("Deuteron beam into cold deuterium", e["dd_target_best"].value, "model"),
        ("Deuteron beam into cold tritium", e["dt_target_best"].value, "model"),
        ("Muon catalysis, D–T", e["muon_gain"].value, "data"),
        ("One D–D collision, random spins", e["dd_random_peak"].value, "limit"),
        ("NIF laser shot, D–T, 2025", e["nif_gain"].value, "data"),
        ("One D–T collision, random spins", e["dt_random_peak"].value, "limit"),
    ]


_STYLES = {
    "data": (_GREEN, "o", "Based on a measurement"),
    "model": (BLUE, "D", "Calculated"),
    "limit": (ORANGE, "<", "Upper limit under stated conditions"),
}


def render(table: list[Entry], path: Path) -> None:
    rows = chart_rows(table)
    fig = Figure(figsize=(12.4, 6.9), facecolor="white")
    fig.text(
        0.03, 0.93, "How far each route is from break-even", fontsize=20, weight="bold", color=INK
    )
    fig.text(
        0.03,
        0.882,
        "Gain is fusion energy divided by energy supplied. Each step on the axes is a power of ten. "
        "The inputs counted differ between rows.",
        fontsize=11.5,
        color=MUTED,
    )
    handles = [
        Line2D([], [], color=c, marker=m, linestyle="none", markersize=8, label=label)
        for c, m, label in _STYLES.values()
    ]
    handles.append(
        Line2D([], [], color=MUTED, linestyle=(0, (6, 4)), lw=1.5, label="Break-even, gain 1")
    )
    fig.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.02, 0.832),
        ncol=4,
        fontsize=10,
        frameon=False,
        labelcolor=INK,
    )
    panels = (
        ((0.275, 0.1, 0.335, 0.645), (-104, 6), range(-100, 1, 20), "All routes"),
        ((0.635, 0.1, 0.235, 0.645), (-10.6, 3.4), range(-10, 3, 2), "Close-up from $10^{-10}$"),
    )
    for box, (low, high), ticks, title in panels:
        ax = fig.add_axes(box)
        ax.set_xlim(low, high)
        ax.set_ylim(len(rows) - 0.5, -0.5)
        ax.set_facecolor("none")
        ax.spines[:].set_visible(False)
        ax.set_title(title, fontsize=11, color=INK, loc="left", pad=8)
        names = [f"$10^{{{t}}}$" if t else "1" for t in ticks]
        ax.set_xticks(list(ticks), names, color=MUTED, fontsize=9.5)
        ax.set_yticks([])
        ax.tick_params(length=0, pad=7)
        ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
        ax.axvline(0, ls=(0, (6, 4)), lw=1.5, color=MUTED, zorder=1)
        for i, (_, gain, kind) in enumerate(rows):
            color, marker, _ = _STYLES[kind]
            x = math.log10(gain)
            if x < low:
                ax.text(low + 0.2, i, "off this scale", fontsize=9, color=MUTED, va="center")
                continue
            ax.plot((x, 0), (i, i), color=color, lw=2, zorder=2)
            ax.plot(x, i, marker=marker, ms=9, color=color, mec="white", mew=1.2, zorder=3)
    for i, (name, gain, _) in enumerate(rows):
        y = 0.1 + 0.645 * (len(rows) - 0.5 - i) / len(rows)
        fig.text(0.03, y, name, fontsize=11, color=INK, va="center")
        fig.text(0.965, y, _number(gain), fontsize=11, color=INK, va="center", ha="right")
    fig.text(0.965, 0.756, "Gain", fontsize=11, color=INK, ha="right", weight="bold")
    fig.savefig(path, dpi=165)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source", type=Path, default=Path("results/refined"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    table = entries(args.source, args.jobs)
    study.save_csv(args.out / "gap.csv", [asdict(e) for e in table])
    render(table, args.out / "gap.png")
    for e in table:
        print(f"{e.id:28s} {e.value:12.5g} {e.unit:16s} {e.evidence}")


if __name__ == "__main__":
    main()
