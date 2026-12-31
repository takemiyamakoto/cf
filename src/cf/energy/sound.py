"""How much a resonant sound wave in the metal could help its deuterons fuse.

A sound wave is far longer than the crystal cell and far slower than a deuteron pair. It
therefore stretches and squeezes every cell almost evenly, and the pairs follow. By default
the rates come from the rigid archive in results/refined, which holds every other atom still.
See docs/sound.md.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from functools import cache
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from scipy import constants as sc
from scipy import optimize, special

from .. import crystals, study
from ..dynamics import FUSION_EV
from ..path_figure import BLUE, GRID, INK, MUTED, ORANGE
from ..qe import HA_EV
from ..refined_replay import LARGEST
from ..required import model

LN10 = math.log(10)
GPA = sc.eV * 1e30 / 1e9  # one eV/Å³

RIGID = Path("results/refined")

# Pure palladium stands in for PdD, whose own strength we could not find. See docs/sound.md.
YOUNG_GPA, POISSON = 121.0, 0.39
SOFT_GPA = 0.060  # yield stress of annealed palladium, Craft (2023), read from a figure
HARD_GPA = 0.500  # highest reported yield stress, Goltsov in Beeri and Dunand (2009)
# Bulk modulus of Pd-H, Pd-D and Pd-T crystals with 0.58 to 0.75 hydrogen per palladium,
# read from figure 3 of Bach, Schwarz and Tuggle, OSTI 977845. Pressures cover it as well.
MEASURED_MODULUS_GPA = (163.0, 180.0)


def ball_strain(yield_gpa: float, young_gpa: float = YOUNG_GPA, poisson: float = POISSON) -> float:
    """Largest strain of every length at the center of a ball that rings in and out.

    The center feels equal pressure from all sides, which does not make metal yield. The
    limit is the first yield anywhere else in the ball (von Mises). Lowest free vibration of
    a uniform elastic ball, with displacement proportional to the Bessel function j1(kr).
    """
    shear = young_gpa / (2 * (1 + poisson))
    ratio = 2 * (1 - poisson) / (1 - 2 * poisson)  # longitudinal over shear modulus
    j = special.spherical_jn
    edge = optimize.brentq(lambda x: ratio * j(0, x) - 4 * j(1, x) / x, 1e-3, math.pi)
    # Per unit displacement times k: center strain 1/3, von Mises stress 2 G |j2|.
    return yield_gpa / (6 * shear * np.abs(j(2, np.linspace(0, edge, 2001))).max())


# Largest change of every length, and whether metal can carry it cycle after cycle. A bar
# stays elastic up to yield stress divided by Young's modulus. The laser pulse was measured
# in a gold film, Temnov et al. (2013). It passes once and does not resonate.
SUSTAINED, TRANSIENT, SCALE = "sustained", "transient", "for scale"
WAVES = {
    "soft palladium bar at its yield point": (SOFT_GPA / YOUNG_GPA, SUSTAINED),
    "hard palladium bar at its yield point": (HARD_GPA / YOUNG_GPA, SUSTAINED),
    "center of a hard palladium ball": (ball_strain(HARD_GPA), SUSTAINED),
    "giant laser pulse": (0.01, TRANSIENT),
    "edge of the archived strains": (0.02, SCALE),
}
STRONGEST = "center of a hard palladium ball"
STIFFENING = (4.0, 5.0, 6.0)  # assumed pressure derivative of the bulk modulus
QUALITY = 1e9  # assumed oscillations before the wave dies out, times 2π
FREQUENCY_HZ = 2e4
FREQUENCIES_HZ = (2e4, 1e6, 1e9)

MICROWAVES_HZ = (2.45e9, 3e10, 3e11)  # a kitchen oven, and up to the top of the range
# Resistivity of pure palladium, WebElements. Palladium deuteride reaches about twice the
# resistance at room temperature, Scaramuzzi (2004).
RESISTIVITY_OHM_M = (10.8e-8, 2 * 10.8e-8)
VIBRATION_MEV = 35.2  # calculated for the pair in PdD at rest, results/refined/README.md


# The crystal


@cache
def _crystals() -> dict[str, crystals.Crystal]:
    return {c.name: c for c in study.structure_set(study.Plan())}


@cache
def elastic(root: Path, material: str = "PdD") -> dict:
    """Bulk modulus from the archived energies at three strains, and the cell at rest."""
    energy, rest = {}, None
    for path in sorted((root / "outer/k6").glob(f"{material}_[+-]*/surface.json")):
        d = json.loads(path.read_bytes())
        at_rest = min(d["points"], key=lambda p: abs(p["r_a"] - d["reference_a"]))
        energy[d["strain"]] = at_rest["energy_ha"] * HA_EV
        if not d["strain"]:
            rest = d
    strain = np.array(sorted(energy))
    curvature, slope, _ = np.polyfit(strain, [energy[s] for s in strain], 2)
    atoms = _crystals()[material].atoms
    volume = rest["volume_a3"]
    modulus = 2 * curvature / (9 * volume) * GPA
    density = atoms.get_masses().sum() * sc.atomic_mass / (atoms.get_volume() * 1e-30)
    return {
        "bulk_modulus_gpa": modulus,
        # The archive uses measured cell sizes, where the electronic energy is not lowest.
        "model_pressure_at_rest_gpa": -slope / (3 * volume) * GPA,
        "spacing_a": rest["reference_a"],
        "volume_a3_per_pair": 2 * volume / atoms.get_chemical_symbols().count("H"),
        "density_g_cm3": density / 1000,
        "sound_speed_m_s": math.sqrt(modulus * 1e9 / density),
    }


def squeeze(modulus_gpa: float, amplitude: float, stiffening: float = 5.0) -> tuple[float, float]:
    """Pressure in GPa and energy in eV/Å³ of the original volume.

    Every length shrinks by `amplitude`. Third-order Birch-Murnaghan equation of state.
    """
    f = ((1 - amplitude) ** -2 - 1) / 2
    extra = stiffening - 4
    pressure = 3 * modulus_gpa * f * (1 + 2 * f) ** 2.5 * (1 + 1.5 * extra * f)
    return pressure, 4.5 * modulus_gpa / GPA * f**2 * (1 + extra * f)


def spacing_change(spacing_a: float, wavelength_a: float) -> float:
    """Largest change of one spacing divided by the largest movement of an atom.

    Atoms in step give 0. Neighbors moving in opposite directions give 2.
    """
    return 2 * abs(math.sin(math.pi * spacing_a / wavelength_a))


def skin_depth(frequency_hz: float, resistivity_ohm_m: float) -> float:
    """Depth in m at which the field of a microwave in metal has dropped to 37%."""
    return math.sqrt(resistivity_ohm_m / (math.pi * frequency_hz * sc.mu_0))


def absorbed_share(frequency_hz: float, resistivity_ohm_m: float) -> float:
    """Share of a microwave that metal turns into heat. It reflects the rest."""
    return 4 * math.sqrt(math.pi * frequency_hz * sc.epsilon_0 * resistivity_ohm_m)


def intensity_w_cm2(pressure_gpa: float) -> float:
    """Intensity of a fully reflected beam that presses on the metal this hard."""
    return pressure_gpa * 1e9 * sc.c / 2 / 1e4


# Fusion during the wave


def archived_rates(table: Path) -> dict[str, dict[float, float]]:
    """Log10 of the undriven rate per second at 300 K, by path without strain and strain."""
    rates = defaultdict(dict)
    with table.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if (r["mesh"], r["quadrature"], r["case"]) != ("6", "finest", LARGEST):
                continue
            if float(r["temperature_k"]) == model.TEMPERATURE_K:
                rates[f"{r['material']}_{r['bond']}"][float(r["strain"])] = float(r["log10_rate_s"])
    if any(sorted(v) != [-0.02, 0, 0.02] for v in rates.values()):
        raise ValueError(f"{table} does not hold three strains for every path")
    return dict(rates)


def over_cycle(rates: dict[float, float], amplitude: float, points: int = 720) -> dict:
    """Rate during one full wave, as log10 of its ratio to the rate at rest.

    Between the archived strains log10 of the rate follows a parabola.
    """
    if amplitude > max(rates):
        raise ValueError("the wave leaves the range of the archived strains")
    strain = np.array(sorted(rates))
    curve = np.polynomial.Polynomial.fit(strain, [rates[s] for s in strain], 2)
    angle = 2 * np.pi * np.arange(points) / points
    change = curve(amplitude * np.sin(angle)) - rates[0]
    return {
        "squeezed_log10": float(curve(-amplitude) - rates[0]),
        "stretched_log10": float(curve(amplitude) - rates[0]),
        "average_log10": float(np.log10(np.mean(np.exp(LN10 * change)))),
        # The same mean minus one, without losing the digits of a weak wave.
        "extra_share": float(np.mean(np.expm1(LN10 * change))),
    }


def energy_return(log10_rest_s: float, extra_share: float, stored_ev: float) -> float:
    """Log10 of the extra fusion energy divided by the sound energy lost, per pair."""
    lost = 2 * math.pi * stored_ev / QUALITY * FREQUENCY_HZ  # eV/s
    return log10_rest_s + math.log10(extra_share * FUSION_EV / lost)


# Tables


def needed_spacing(table: Path) -> tuple[float, float]:
    """Range of spacings that give 1 W/cm³ with 0.2 Å screening."""
    with table.open(encoding="utf-8", newline="") as f:
        found = [
            float(r["distance_a"])
            for r in csv.DictReader(f)
            if r["criterion"] == "power" and float(r["screening_a"]) == 0.2
        ]
    return min(found), max(found)


def squeeze_rows(cell: dict, needed: tuple[float, float]) -> list[dict]:
    rows = []
    moduli = (*MEASURED_MODULUS_GPA, cell["bulk_modulus_gpa"])
    for name, (amplitude, kind) in {**WAVES, "ten percent": (0.1, SCALE)}.items():
        pressure, energy = squeeze(cell["bulk_modulus_gpa"], amplitude)
        others = [squeeze(m, amplitude, k)[0] for m in moduli for k in STIFFENING]
        rows.append(
            {
                "case": name,
                "kind": kind,
                "amplitude_pct": 100 * amplitude,
                "spacing_a": cell["spacing_a"] * (1 - amplitude),
                "pressure_gpa": pressure,
                "pressure_low_gpa": min(others),
                "pressure_high_gpa": max(others),
                "energy_ev_per_pair": energy * cell["volume_a3_per_pair"],
                "density_g_cm3": cell["density_g_cm3"] / (1 - amplitude) ** 3,
            }
        )
    for name, spacing in zip(("needed, closest", "needed, farthest"), needed, strict=True):
        shrink = spacing / cell["spacing_a"]
        rows.append(
            {
                "case": name,
                "kind": "needed",
                "amplitude_pct": 100 * (1 - shrink),
                "spacing_a": spacing,
                "density_g_cm3": cell["density_g_cm3"] / shrink**3,
            }
        )
    return rows


def wave_rows(cell: dict) -> list[dict]:
    """Movement of the atoms and change of one spacing, also in the strongest resonance."""
    rows = []
    strain = WAVES[STRONGEST][0]
    for f in FREQUENCIES_HZ:
        length = cell["sound_speed_m_s"] / f * 1e10
        change = spacing_change(cell["spacing_a"], length)
        movement = strain * length / (2 * math.pi)
        rows.append(
            {
                "frequency_hz": f,
                "wavelength_m": length * 1e-10,
                "spacings_per_wave": length / cell["spacing_a"],
                "spacing_change_per_movement": change,
                "strongest_movement_m": movement * 1e-10,
                "strongest_spacing_change_a": change * movement,
            }
        )
    return rows


def microwave_rows(cell: dict, squeezed: list[dict]) -> list[dict]:
    """How microwaves act on PdD, for the lowest and highest resistance."""
    strongest = next(r for r in squeezed if r["case"] == STRONGEST)
    rows = []
    for f in MICROWAVES_HZ:
        depths = [skin_depth(f, r) for r in RESISTIVITY_OHM_M]
        shares = [absorbed_share(f, r) for r in RESISTIVITY_OHM_M]
        decay = (1 + 1j) * cell["spacing_a"] * 1e-10 / min(depths)
        rows.append(
            {
                "frequency_hz": f,
                "depth_low_m": min(depths),
                "depth_high_m": max(depths),
                "absorbed_low": min(shares),
                "absorbed_high": max(shares),
                # Largest difference between the pushes on two neighbors, as a share of either.
                "push_difference": abs(np.expm1(-decay)),
                "pair_vibrations_per_wave": VIBRATION_MEV * 1e-3 * sc.eV / sc.h / f,
                # Pressing directly as hard as the strongest resonance squeezes.
                "intensity_low_w_cm2": intensity_w_cm2(strongest["pressure_low_gpa"]),
                "intensity_high_w_cm2": intensity_w_cm2(strongest["pressure_high_gpa"]),
            }
        )
    return rows


def rate_rows(rates: dict[str, dict[float, float]], root: Path) -> list[dict]:
    needed = -model.log10_power(0.0, model.pair_density_cm3())
    rows = []
    for path, by_strain in sorted(rates.items()):
        material = path.rpartition("_")[0]
        cell = elastic(root, material)
        for name, (amplitude, kind) in WAVES.items():
            wave = over_cycle(by_strain, amplitude)
            stored = squeeze(cell["bulk_modulus_gpa"], amplitude)[1] * cell["volume_a3_per_pair"]
            average = by_strain[0] + wave["average_log10"]
            rows.append(
                {
                    "path": path,
                    "material": material,
                    "case": name,
                    "kind": kind,
                    "amplitude_pct": 100 * amplitude,
                    "log10_rest_s": by_strain[0],
                    **wave,
                    "log10_average_s": average,
                    "log10_short_of_1_w_cm3": needed - average,
                    "log10_energy_return": energy_return(by_strain[0], wave["extra_share"], stored),
                }
            )
    return rows


def source_rows(root: Path, rates: Path, needed: Path) -> list[dict]:
    """Checksum of every archived file behind the tables."""
    files = [rates, needed, *sorted((root / "outer/k6").glob("*/surface.json"))]
    return [
        {"file": f.as_posix(), "sha256": hashlib.sha256(f.read_bytes()).hexdigest()} for f in files
    ]


# Figure


def render(rates: dict, cell: dict, squeezed: list[dict], source: str, path: Path) -> None:
    style = {"font.family": "DejaVu Sans", "text.color": INK, "axes.spines.top": False}
    style |= {"axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": GRID}
    with mpl.rc_context(style):
        fig = Figure(figsize=(12.6, 6.0), facecolor="white")
        fig.text(0.035, 0.92, "Sound barely moves the deuterons", size=19, weight="bold")
        fig.text(
            0.035,
            0.868,
            "Even a giant laser pulse leaves them more than 30 times too far apart, and squeezing "
            "slows the calculated fusion rate.",
            size=11.5,
            color=MUTED,
        )

        ax = fig.add_axes([0.2, 0.14, 0.27, 0.58])
        ax.set_title("Deuteron spacing in PdD (Å)", size=11.5, loc="left", x=-0.6, pad=36)
        by_case = {r["case"]: r["spacing_a"] for r in squeezed}
        rest = cell["spacing_a"]
        shown = (
            ("At rest", rest, f"{rest:.2f}", INK),
            ("Strongest resonance,\nhard palladium", by_case[STRONGEST], None, BLUE),
            ("Giant laser pulse,\n1%, passes once", by_case["giant laser pulse"], None, BLUE),
            ("Needed for\n1 W/cm³", by_case["needed, farthest"], None, ORANGE),
        )
        for y, (_, x, text, color) in enumerate(shown):
            ax.plot(x, y, "o", ms=11, color=color, mec="white", mew=1.5, zorder=3)
            right = x > 1
            ax.annotate(
                text or f"{x:.2f}",
                (x, y),
                xytext=(-12 if right else 12, 0),
                textcoords="offset points",
                ha="right" if right else "left",
                va="center",
                size=11,
            )
        ax.set_xscale("log")
        ax.set_xlim(0.05, 4)
        ax.set_ylim(len(shown) - 0.5, -0.5)
        ax.set_xticks([0.1, 1], ["0.1", "1"], color=MUTED)
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_yticks(range(len(shown)), [s[0] for s in shown], color=INK, size=10.5)
        ax.set_xlabel("Logarithmic scale", color=MUTED, labelpad=8)

        ax2 = fig.add_axes([0.59, 0.14, 0.37, 0.58])
        ax2.set_title("Fusion rate compared with rest", size=11.5, loc="left", x=-0.25, pad=36)
        best = {}
        for name, by_strain in rates.items():
            material = name.rpartition("_")[0]
            if material not in best or by_strain[0] > best[material][0]:
                best[material] = by_strain
        x = np.linspace(-0.02, 0.02, 81)
        for material, by_strain in sorted(best.items(), key=lambda m: m[0].startswith("Pd")):
            strain = np.array(sorted(by_strain))
            curve = np.polynomial.Polynomial.fit(strain, [by_strain[s] for s in strain], 2)
            color = BLUE if material.startswith("Pd") else ORANGE
            ax2.plot(100 * x, curve(x) - by_strain[0], color=color, lw=2, zorder=3)
        ax2.axhline(0, color=MUTED, lw=1, zorder=1)
        ax2.axvline(0, color=MUTED, lw=1, zorder=1)
        ax2.set_xlim(-2, 2)
        ax2.set_ylim(-4.3, 4.3)
        ax2.set_xticks([-2, -1, 0, 1, 2], ["2%", "1%", "0", "1%", "2%"], color=MUTED)
        ax2.set_yticks(
            [-4, -2, 0, 2, 4],
            ["10,000× slower", "100× slower", "same", "100× faster", "10,000× faster"],
            color=MUTED,
            size=9.5,
        )
        ax2.set_xlabel("Squeezed  ←  change of every length  →  stretched", color=MUTED, labelpad=8)
        ax2.legend(
            handles=[Line2D([], [], color=c, lw=2) for c in (BLUE, ORANGE)],
            labels=["Palladium crystals (2)", "Titanium, zirconium and yttrium crystals (8)"],
            loc="lower left",
            bbox_to_anchor=(-0.265, 0.99),
            ncol=2,
            frameon=False,
            fontsize=9.5,
            handlelength=1.4,
            columnspacing=1.4,
        )
        for a in (ax, ax2):
            a.set_axisbelow(True)
            a.grid(axis="x" if a is ax else "both", color=GRID, lw=0.8)
            a.tick_params(length=0, pad=8)
        fig.text(0.965, 0.022, source, size=9, color=MUTED, ha="right")
        fig.savefig(path, dpi=165)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m cf.energy.sound", description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/sound"))
    parser.add_argument("--source", type=Path, default=RIGID)
    parser.add_argument("--rates", type=Path, help="default: thermal.csv in the source")
    parser.add_argument("--needed", type=Path, default=Path("results/required/crossings.csv"))
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    cell = elastic(args.source)
    table = args.rates or args.source / "thermal.csv"
    rates = archived_rates(table)
    squeezed = squeeze_rows(cell, needed_spacing(args.needed))
    columns = squeezed[0].keys()
    study.save_csv(args.out / "squeeze.csv", [{k: r.get(k) for k in columns} for r in squeezed])
    study.save_csv(args.out / "waves.csv", wave_rows(cell))
    study.save_csv(args.out / "microwaves.csv", microwave_rows(cell, squeezed))
    study.save_csv(args.out / "rates.csv", rate_rows(rates, args.source))
    study.save_csv(args.out / "source.csv", source_rows(args.source, table, args.needed))
    source = f"Rates at 300 K from {table.as_posix()}"
    if table == RIGID / "thermal.csv":
        source += ", the rigid archive: every other atom is held still"
    render(rates, cell, squeezed, source + ".", args.out / "sound.png")
    print(json.dumps(cell, indent=2))


if __name__ == "__main__":
    main()
