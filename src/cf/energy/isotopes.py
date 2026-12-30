"""Replay the archived crystal paths with proton-deuteron and other isotope pairs.

The electronic curves do not depend on the nuclear masses. The vibrations,
tunneling, contact coefficient and energy release do. See docs/isotopes.md.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from dataclasses import dataclass, replace
from functools import cache
from pathlib import Path

import numpy as np
from scipy import constants as sc
from threadpoolctl import threadpool_limits

from .. import approach, dynamics, inner, molecule, nonlinear, pair, refined_pw, study

SOURCE = Path("results/refined")
OUTER_MESH, QUADRATURE = 6, "finest"
MOTIONS = ("free", "harmonic", "midpoint")
BASE = nonlinear.Mesh()
CHECKS = {
    "levels": nonlinear.Mesh(64, 0.003, 40),
    "radial": nonlinear.Mesh(40, 0.0015, 40),
    "time": nonlinear.Mesh(40, 0.003, 160),
    "all": nonlinear.Mesh(64, 0.0015, 160),
}
COUPLINGS = (0.001, 0.004, 0.01, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20, 0.25)
CYCLES = (3, 10, 20)
BASES = (40, 64)
HARD_PATHS = 3
MAX_EDGE = 0.01  # contact from the highest retained levels
MAX_SHIFT = 0.05  # change in log10 gain between the two largest bases
# Energy that lets one hydrogen atom leave its site: measured in Pd, calculated in YH2.
# The dihydrides of Ti and Zr use the YH2 value. A pair may hold twice this.
ESCAPE_EV = {"Pd": 0.23}
ESCAPE_DIHYDRIDE_EV = 0.87
STAGES = ("scan", "check", "drives")
_PATCHED = ("_MU", "_KINETIC", "_S0", "CONTACT_A3_S")


def _mev(name):
    return sc.physical_constants[f"{name} mass energy equivalent in MeV"][0]


@dataclass(frozen=True)
class Isotopes:
    """One bound pair. S(0) is for an unpolarized beam, in eV barn."""

    name: str
    light: str
    heavy: str
    s0_ev_b: float
    release_ev: float

    @property
    def masses_kg(self) -> tuple[float, float]:
        a, b = (sc.physical_constants[f"{n} mass"][0] for n in (self.light, self.heavy))
        return a, b

    @property
    def reduced_mass_kg(self) -> float:
        a, b = self.masses_kg
        return a * b / (a + b)

    @property
    def midpoint_mass_kg(self) -> float:
        """Inertia of the separation when the geometric midpoint is held fixed."""
        return sum(self.masses_kg) / 4

    @property
    def asymmetry(self) -> float:
        """(m2 - m1)/(m1 + m2). A uniform field pulls the pair apart with this charge."""
        a, b = self.masses_kg
        return (b - a) / (a + b)

    @property
    def contact_a3_s(self) -> float:
        s0 = self.s0_ev_b * sc.eV * 1e-28
        return s0 / (math.pi * sc.alpha * self.reduced_mass_kg * sc.c * sc.angstrom**3)


# D-D keeps the project's S(0) and mean release, so it reproduces the old contact model.
DD = Isotopes("D-D", "deuteron", "deuteron", 0.11e6, dynamics.FUSION_EV)
# Solar fusion III recommendation. The entire release counts, including the 5.5 MeV photon.
PD = Isotopes(
    "p-D", "proton", "deuteron", 0.203, 1e6 * (_mev("proton") + _mev("deuteron") - _mev("helion"))
)
# Bosch-Hale fit between 0.5 and 1 keV.
DT = Isotopes(
    "D-T",
    "deuteron",
    "triton",
    11.7e6,
    1e6 * (_mev("deuteron") + _mev("triton") - _mev("alpha particle") - _mev("neutron")),
)
PAIRS = (DD, PD, DT)
# Koonin & Nauenberg (1989): contact coefficient in cm³/s and log10 rate per second.
KOONIN = {"D-D": (1.5e-16, -63.5), "p-D": (5.2e-22, -55.0), "D-T": (1.3e-14, -68.9)}


@contextmanager
def swapped(isotopes: Isotopes, motion: str = "free"):
    """Use another pair inside cf.pair and always restore the original constants.

    This changes module globals, so use separate processes rather than threads.
    """
    if motion not in MOTIONS:
        raise ValueError("unknown motion")
    saved = {name: getattr(pair, name) for name in _PATCHED}
    mass = isotopes.midpoint_mass_kg if motion == "midpoint" else isotopes.reduced_mass_kg
    values = (
        mass,
        sc.hbar**2 / (2 * mass * sc.eV * sc.angstrom**2),
        isotopes.s0_ev_b * sc.eV * 1e-28,
        isotopes.contact_a3_s,
    )
    try:
        for name, value in zip(_PATCHED, values, strict=True):
            setattr(pair, name, value)
        yield
    finally:
        for name, value in saved.items():
            setattr(pair, name, value)


class Tethered:
    """Charge the pair for sliding off its midpoint while its centre of mass stays put.

    With equal springs k at both sites the stretch curvature is V'' = k/2 and the
    midpoint spring is 2k = 4V''. The midpoint slides by asymmetry*(d-r)/2.
    """

    def __init__(self, surface, isotopes: Isotopes, step_a: float = 0.14):
        self.surface = surface
        self.reference, self.outer = surface.reference, surface.outer
        d = self.reference
        low, mid, high = surface(np.array([d - step_a, d, d + step_a]))
        self.curvature = float(low + high - 2 * mid) / step_a**2
        if not self.curvature > 0:
            raise ValueError("the original site is not a minimum along this path")
        self.spring = self.curvature * isotopes.asymmetry**2

    def __call__(self, r_a):
        r = np.asarray(r_a, float)
        return self.surface(r) + 0.5 * self.spring * (r - self.reference) ** 2


@cache
def _tasks():
    return {task[0]: task for task in approach.paths()}


def load(name: str, source=SOURCE):
    """Rebuild one path from the archived 6³ plane-wave output and finest inner grid."""
    source = Path(source)
    task = _tasks()[name]
    outer = refined_pw.verify(task, OUTER_MESH, source / "outer")
    file = source / "inner" / QUADRATURE / "periodic" / f"{name}.json"
    record = dict(outer, inner=json.loads(file.read_bytes()))
    inner._check_energies(record["inner"], ("paths", 2, *task))
    return record, inner.Surface(record)


def pair_density_cm3(name: str) -> float:
    """Every hydrogen nucleus belongs to exactly one pair of the chosen isotopes."""
    atoms = _tasks()[name][1].atoms
    return float((atoms.numbers == 1).sum()) / 2 / atoms.get_volume() * 1e24


def lattice_limit_ev(material: str) -> float:
    """Vibrational energy at which both nuclei could leave their sites."""
    return 2 * ESCAPE_EV.get(material[:2], ESCAPE_DIHYDRIDE_EV)


def spectrum(surface, isotopes: Isotopes, motion="free", mesh=BASE):
    potential = Tethered(surface, isotopes) if motion == "harmonic" else surface
    with swapped(isotopes, motion):
        return nonlinear.spectrum(potential, mesh)[0]


def drive(s, isotopes: Isotopes, *, wall_ev, density_cm3, steps, **settings) -> dict:
    """One driven window with gross and above-thermal output per unit positive work."""
    plan = study.Plan()
    settings = {"temperature_k": plan.drive_temperature_k, **settings}
    rho = np.empty((len(s.energies_ev),) * 2, complex)
    while True:
        config = dynamics.Drive(
            steps_per_cycle=steps,
            relaxation_fs=plan.relaxation_fs,
            dephasing_fs=plan.dephasing_fs,
            **settings,
        )
        try:
            trace = dynamics.propagate(s, config, integrated_density=rho)
            break
        except ValueError as error:
            if "under-resolved" not in str(error) or steps > 2048:
                raise
            steps *= 2
    out = trace.summary()
    # dynamics credits the mean D-D release to every event.
    out["log10_gain"] += math.log10(isotopes.release_ev / dynamics.FUSION_EV)
    log_time = math.log10(out["duration_fs"] * 1e-15)
    thermal = pair.thermal_log10_rate(s, config.temperature_k)
    out.update(study.incremental(out, thermal + log_time))
    # Which vibrational energies supply the contact, using time-averaged populations?
    contact = rho.diagonal().real * 10.0 ** (s.log10_rates - max(s.log10_rates))
    contact /= contact.sum()
    levels = s.energies_ev - s.energies_ev[0]
    joules = isotopes.release_ev * sc.eV
    gross = out["log10_events"] - log_time + math.log10(density_cm3 * joules)
    ratio = out["log10_abs_incremental_gain"]
    force = float(np.max(abs(trace.force_ev_a)))
    charge = isotopes.asymmetry
    return dict(
        temperature_k=config.temperature_k,
        coupling=config.coupling,
        cycles=config.cycles,
        phase_deg=config.phase_deg,
        steps=steps,
        gap_mev=1000 * float(levels[1]),
        duration_fs=out["duration_fs"],
        positive_work_ev=out["positive_work_ev"],
        log10_events=out["log10_events"],
        log10_rate_s=out["log10_events"] - log_time,
        log10_thermal_rate_s=thermal,
        log10_rate_boost=out["log10_rate_boost"],
        log10_gain=out["log10_gain"],
        excess_sign=out["increment_sign"],
        log10_excess_gain=ratio,
        log10_power_w_cm3=gross,
        log10_excess_power_w_cm3=None if ratio is None else gross + ratio - out["log10_gain"],
        drive_power_w_cm3=density_cm3
        * out["positive_work_ev"]
        * sc.eV
        / (out["duration_fs"] * 1e-15),
        pairs_cm3=density_cm3,
        edge_contact_fraction=out["max_edge_contact_fraction"],
        peak_energy_ev=float(np.max(trace.excess_ev)),
        peak_excursion_a=out["peak_excursion_a"],
        contact_energy_ev=float(contact @ levels),
        contact_above_wall=float(contact[s.energies_ev > wall_ev].sum()),
        peak_force_ev_a=force,
        field_v_m=force * 1e10 / charge if charge else None,
    )


def _identity(name, isotopes, motion, levels, dx_a):
    material, strain, bond = (_tasks()[name][1].name, _tasks()[name][2], _tasks()[name][3])
    return dict(
        path=name,
        material=material,
        strain=strain,
        bond="%d-%d" % bond,
        pair=isotopes.name,
        motion=motion,
        levels=levels,
        dx_a=dx_a,
    )


def _pulses(s, surface, name, isotopes, motion, mesh, phases, **settings):
    base = _identity(name, isotopes, motion, mesh.levels, mesh.dx_a)
    common = dict(
        wall_ev=float(surface(surface.outer)),
        density_cm3=pair_density_cm3(name),
        steps=mesh.steps_for_gap(s.energies_ev[1] - s.energies_ev[0]),
    )
    rows = [{**base, **drive(s, isotopes, phase_deg=p, **common, **settings)} for p in phases]
    for row in rows:
        row["lattice_limit_ev"] = lattice_limit_ev(row["material"])
        row["within_lattice"] = row["contact_energy_ev"] <= row["lattice_limit_ev"]
    return rows


def scan_path(name, source=SOURCE):
    """All pairs at the standard settings, plus the two slower p-D motions."""
    plan = study.Plan()
    _, surface = load(name, source)
    thermal, driven = [], []
    for isotopes, motion in ((DD, "free"), (DT, "free"), *((PD, m) for m in MOTIONS)):
        s = spectrum(surface, isotopes, motion)
        base = _identity(name, isotopes, motion, BASE.levels, BASE.dx_a)
        for t in plan.temperatures_k:
            rate = pair.thermal_log10_rate(s, t)
            power = math.log10(pair_density_cm3(name) * isotopes.release_ev * sc.eV)
            thermal.append(
                dict(
                    **base,
                    temperature_k=t,
                    log10_rate_s=rate,
                    log10_power_w_cm3=rate + power,
                    edge_contact_fraction=study.thermal_tail(s, t),
                )
            )
        driven += _pulses(
            s,
            surface,
            name,
            isotopes,
            motion,
            BASE,
            plan.phases_deg,
            coupling=plan.couplings[0],
        )
    return thermal, driven


def check_path(name, source=SOURCE):
    """Refine the vibrational basis, radial step and time step one at a time."""
    plan = study.Plan()
    _, surface = load(name, source)
    rows = []
    for label, mesh in {"reference": BASE, **CHECKS}.items():
        s = spectrum(surface, PD, mesh=mesh)
        for row in _pulses(
            s, surface, name, PD, "free", mesh, plan.phases_deg, coupling=plan.couplings[0]
        ):
            rows.append(dict(check=label, **row))
    reference = {r["phase_deg"]: r for r in rows if r["check"] == "reference"}
    for row in rows:
        old = reference[row["phase_deg"]]
        row["gain_change_log10"] = row["log10_gain"] - old["log10_gain"]
        row["rate_change_log10"] = row["log10_rate_s"] - old["log10_rate_s"]
    return rows


def ladder_path(item, source=SOURCE):
    """Raise the drive for one path, isotope pair and phase in three basis sizes."""
    name, pair_name, phase = item
    isotopes = next(p for p in PAIRS if p.name == pair_name)
    _, surface = load(name, source)
    rows = []
    for levels in BASES:
        mesh = replace(BASE, levels=levels)
        s = spectrum(surface, isotopes, mesh=mesh)
        for cycles in CYCLES:
            for coupling in COUPLINGS:
                rows += _pulses(
                    s,
                    surface,
                    name,
                    isotopes,
                    "free",
                    mesh,
                    (phase,),
                    coupling=coupling,
                    cycles=cycles,
                )
    return trust(rows)


def trust(rows):
    """Accept a gain only if the largest basis is converged and its edge is quiet."""
    groups = defaultdict(dict)
    for row in rows:
        key = row["path"], row["pair"], row["phase_deg"], row["cycles"], row["coupling"]
        groups[key][row["levels"]] = row
    for group in groups.values():
        *_, second, largest = (group[n] for n in sorted(group))
        shift = largest["log10_gain"] - second["log10_gain"]
        accepted = bool(
            abs(shift) < MAX_SHIFT
            and max(second["edge_contact_fraction"], largest["edge_contact_fraction"]) < MAX_EDGE
        )
        for row in group.values():
            row["last_basis_change_log10"] = shift
            row["trusted"] = accepted
    return rows


def molecules(*, dx_a=0.001):
    """Free D₂, HD and DT against Koonin and Nauenberg's published rates."""
    rows = []
    radius = 2e-4 * molecule._BOHR_A
    for isotopes in PAIRS:
        with swapped(isotopes):
            s = pair._states(molecule.potential_ev, 0.74, 0.38, 1, dx_a)
            energy = float(s.energies_ev[0])
            log_u = pair._regular_log_solution(
                molecule.potential_ev, energy, np.array([radius]), dx_a
            )[0]
        point = float(s.log10_rates[0])
        growth = 2 * (float(log_u) - math.log(radius)) / math.log(10)
        coefficient, published = KOONIN[isotopes.name]
        matched = point + growth + math.log10(coefficient * 1e24 / isotopes.contact_a3_s)
        rows.append(
            dict(
                pair=isotopes.name,
                dx_a=dx_a,
                reduced_mass_u=isotopes.reduced_mass_kg / sc.atomic_mass,
                s0_ev_b=isotopes.s0_ev_b,
                contact_cm3_s=isotopes.contact_a3_s * 1e-24,
                release_mev=isotopes.release_ev / 1e6,
                ground_energy_ev=energy,
                log10_point_rate_s=point,
                koonin_contact_cm3_s=coefficient,
                log10_matched_rate_s=matched,
                koonin_log10_rate_s=published,
                difference_log10=matched - published,
            )
        )
    return rows


def _read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def compare_channels(driven, source=SOURCE):
    """Contact D-D gain over the project's six-channel gain at identical pulses."""
    from ..refined_replay import LARGEST

    wanted = {(r["path"], r["phase_deg"]): r for r in driven if r["pair"] == "D-D"}
    groups = defaultdict(list)
    for row in _read(Path(source) / "driven.csv"):
        if (row["case"], row["mesh"], row["quadrature"]) != (LARGEST, str(OUTER_MESH), QUADRATURE):
            continue
        mine = wanted.pop((row["path"], float(row["phase_deg"])))
        work = mine["positive_work_ev"] / float(row["positive_work_ev"])
        if abs(work - 1) > 1e-9:
            raise ValueError("the two D-D replays used different pulses")
        groups[row["path"]].append(
            (
                mine["log10_gain"],
                float(row["log10_gain"]),
                mine["log10_rate_s"] - float(row["log10_rate_s"]),
            )
        )
    if wanted:
        raise ValueError("missing six-channel result")
    rows = []
    for name, values in groups.items():
        contact, channels, rates = np.array(values).T
        ratios = 10 ** (contact - channels)
        rows.append(
            dict(
                path=name,
                phases=len(values),
                contact_log10_gain=contact.max(),
                six_channel_log10_gain=channels.max(),
                gain_ratio=10 ** (contact.max() - channels.max()),
                min_gain_ratio=ratios.min(),
                max_gain_ratio=ratios.max(),
                min_rate_ratio=10 ** rates.min(),
                max_rate_ratio=10 ** rates.max(),
            )
        )
    return rows


def best_per_path(driven):
    """Highest gross gain over pulse phase for each pair and motion on each path."""
    best = {}
    for row in driven:
        key = row["path"], row["pair"], row["motion"]
        if key not in best or row["log10_gain"] > best[key]["log10_gain"]:
            best[key] = row
    return best


def tabulate(driven, channels):
    """One row per path. Improvements are differences of base-10 logarithms."""
    best = best_per_path(driven)
    six = {r["path"]: r["six_channel_log10_gain"] for r in channels}
    rows = []
    for name in dict.fromkeys(r["path"] for r in driven):
        pd, dd, dt = (best[name, p, "free"] for p in ("p-D", "D-D", "D-T"))
        lower = {m: best[name, "p-D", m]["log10_gain"] for m in MOTIONS[1:]}
        rows.append(
            dict(
                path=name,
                material=pd["material"],
                strain=pd["strain"],
                bond=pd["bond"],
                phase_deg=pd["phase_deg"],
                log10_rate_s=pd["log10_rate_s"],
                positive_work_ev=pd["positive_work_ev"],
                log10_gain=pd["log10_gain"],
                excess_sign=pd["excess_sign"],
                log10_excess_gain=pd["log10_excess_gain"],
                log10_gain_harmonic=lower["harmonic"],
                log10_gain_midpoint=lower["midpoint"],
                log10_gain_dd=dd["log10_gain"],
                log10_gain_dd_channels=six[name],
                log10_gain_dt=dt["log10_gain"],
                gain_improvement_log10=pd["log10_gain"] - dd["log10_gain"],
                gain_improvement_channels_log10=pd["log10_gain"] - six[name],
                rate_improvement_log10=pd["log10_rate_s"] - dd["log10_rate_s"],
                log10_power_w_cm3=pd["log10_power_w_cm3"],
                log10_excess_power_w_cm3=pd["log10_excess_power_w_cm3"],
                drive_power_w_cm3=pd["drive_power_w_cm3"],
                pairs_cm3=pd["pairs_cm3"],
            )
        )
    rows.sort(key=lambda r: -r["log10_gain"])
    return rows


def leaders(paths):
    """The path with the highest p-D gain in each crystal, best crystal first."""
    chosen = {}
    for row in paths:
        chosen.setdefault(row["material"], row)
    return list(chosen.values())


def _pretty(x):
    a, b = f"{10 ** (x - math.floor(x)):.1f}", math.floor(x)
    if a == "10.0":
        a, b = "1.0", b + 1
    return rf"${a}\times10^{{{b}}}$"


def render(paths, target):
    """Best energy return per crystal for each pair, against break-even."""
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    from ..inner_figure import NAMES
    from ..path_figure import GRID, INK, MUTED

    rows = leaders(paths)
    highest = {
        key: {m: max(r[key] for r in paths if r["material"] == m) for m in NAMES}
        for key in ("log10_gain_dd", "log10_gain_dt")
    }
    marks = (
        ("D–T", "log10_gain_dt", "#00b894", "D", 8),
        ("D–D", "log10_gain_dd", "#257de0", "s", 8),
        ("p–D", "log10_gain", "#f47230", "o", 10),
    )
    fig = Figure(figsize=(12, 6.9), facecolor="white")
    ax = fig.add_axes((0.165, 0.185, 0.655, 0.6))
    fig.text(
        0.03,
        0.925,
        f"Proton–deuteron pairs do {rows[0]['gain_improvement_log10']:.0f} powers of ten better "
        f"and remain {-rows[0]['log10_gain']:.0f} short of break-even",
        fontsize=16,
        weight="bold",
        color=INK,
    )
    fig.text(
        0.03,
        0.876,
        "Highest fusion energy out per unit of positive drive work in each crystal, standard drive",
        fontsize=11.5,
        color=MUTED,
    )
    for i, row in enumerate(rows):
        for _, key, color, marker, size in marks:
            value = row[key] if key == "log10_gain" else highest[key][row["material"]]
            if key == "log10_gain":
                ax.plot(
                    [row["log10_gain_midpoint"], value],
                    [i, i],
                    color=color,
                    lw=2,
                    solid_capstyle="round",
                    zorder=3,
                )
            ax.plot(
                value,
                i,
                marker=marker,
                ms=size,
                color=color,
                markeredgecolor="white",
                markeredgewidth=1.5,
                zorder=4,
            )
        fig.text(
            0.905,
            0.185 + 0.6 * (len(rows) - 0.5 - i) / len(rows),
            _pretty(row["log10_gain"]),
            fontsize=11,
            color=INK,
            ha="center",
            va="center",
        )
    fig.text(0.905, 0.802, "p–D gain", fontsize=10.5, weight="bold", color=INK, ha="center")
    ax.axvline(0, color=MUTED, lw=1.5, ls=(0, (6, 4)), zorder=2)
    ax.text(-1.5, -0.32, "Break-even, gain 1", color=INK, fontsize=10, ha="right", va="center")
    ax.set_xlim(-120, 3)
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ticks = range(-120, 1, 20)
    ax.set_xticks(ticks, [f"$10^{{{t}}}$" if t else "1" for t in ticks], color=MUTED, fontsize=10)
    ax.set_yticks(range(len(rows)), [NAMES[r["material"]] for r in rows], color=INK, fontsize=11)
    ax.tick_params(length=0, pad=8)
    ax.spines[:].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_xlabel("Energy gain (log scale)", color=MUTED, fontsize=10.5, labelpad=8)
    fig.legend(
        handles=[
            Line2D([], [], marker=m, ms=s, color=c, ls="none", label=label)
            for label, _, c, m, s in reversed(marks)
        ]
        + [Line2D([], [], color=marks[-1][2], lw=2, label="p–D if the midpoint cannot slide")],
        loc="center left",
        bbox_to_anchor=(0.02, 0.828),
        ncol=4,
        fontsize=10.5,
        frameon=False,
        labelcolor=INK,
        handletextpad=0.5,
    )
    fig.text(
        0.03,
        0.035,
        "Simple contact rate, 6³ electronic grid, 300 K. Each pair is shown at its own best bond, "
        "strain and pulse phase.\nThe line shows the slower limit for unequal masses. "
        "Gains credit all fusion energy, including photons and neutrons.",
        fontsize=9.5,
        color=MUTED,
        linespacing=1.5,
    )
    fig.savefig(target, dpi=165)


def _worker(job):
    stage, item, source = job
    with threadpool_limits(limits=1):
        return {"scan": scan_path, "check": check_path, "drives": ladder_path}[stage](item, source)


def _parallel(stage, items, source, jobs):
    """Run independent paths side by side and return them in the requested order."""
    start, results = time.monotonic(), {}
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        futures = {pool.submit(_worker, (stage, item, source)): item for item in items}
        for future in as_completed(futures):
            item = futures[future]
            results[item] = future.result()
            elapsed = time.monotonic() - start
            print(f"{stage} {len(results)}/{len(items)} {item} {elapsed:.0f} s", flush=True)
    return [results[item] for item in items]


def _numbers(rows):
    """Restore the types that a CSV file loses."""
    for row in rows:
        for key, value in row.items():
            try:
                row[key] = float(value)
            except ValueError:
                pass
    return rows


def run(out, source=SOURCE, jobs=1, stages=STAGES):
    """Later stages read the ranking in paths.csv, so they can run on their own."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if "scan" in stages:
        study.save_csv(out / "molecules.csv", molecules())
        parts = _parallel("scan", list(_tasks()), source, jobs)
        driven = [r for _, d in parts for r in d]
        study.save_csv(out / "thermal.csv", [r for t, _ in parts for r in t])
        study.save_csv(out / "driven.csv", driven)
        channels = compare_channels(driven, source)
        study.save_csv(out / "channels.csv", channels)
        study.save_csv(out / "paths.csv", tabulate(driven, channels))
    paths = _numbers(_read(out / "paths.csv"))
    render(paths, out / "gains.png")
    top = leaders(paths)
    if "check" in stages:
        parts = _parallel("check", [r["path"] for r in top], source, jobs)
        study.save_csv(out / "convergence.csv", [r for part in parts for r in part])
    if "drives" in stages:
        items = [(r["path"], "p-D", r["phase_deg"]) for r in top[:HARD_PATHS]]
        items.append((top[0]["path"], "D-D", top[0]["phase_deg"]))
        parts = _parallel("drives", items, source, jobs)
        study.save_csv(out / "drives.csv", [r for part in parts for r in part])
    return paths


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--stages", nargs="+", choices=STAGES, default=STAGES)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    best = run(args.out, args.source, args.jobs, args.stages)[0]
    print(f"best p-D gain 10^{best['log10_gain']:.2f} on {best['path']}")


if __name__ == "__main__":
    main()
