"""Shock waves inside a collapsing bubble, followed shell by shell.

The uniform model in cavitation.py heats all the gas equally. Here the gas is cut into thin
shells, so a shock can form and focus on the center. The water is followed as well, so its
wall may move faster than sound. See docs/cavitation.md.
"""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from numpy.typing import NDArray
from scipy import constants as sc

from .. import study
from ..path_figure import BLUE, GRID, INK, MUTED
from . import cavitation as cav

_FIELDS = (
    *((n, ctypes.c_int) for n in ("shells", "cells", "history", "snapshots")),
    *((n, ctypes.c_double) for n in ("cv", "k", "mass", "pack_v", "pack_k", "pack_slope")),
    *((n, ctypes.c_double) for n in ("cross", "wall_t", "far_p")),
    *((n, ctypes.c_double) for n in ("rho0", "stiff", "power", "stretch")),
    *((n, ctypes.c_double) for n in ("quadratic", "linear", "cfl", "end", "rebound")),
    *((n, ctypes.c_double) for n in ("table_low", "table_step")),
    *((n, ctypes.c_int) for n in ("table", "piston")),
    ("wall_u", ctypes.c_double),
    ("plasma", ctypes.c_int),
)
_OUT = "time_s smallest_radius_m peak_k peak_time_s fusions beyond fastest energy energy0 work kept fluid_k"


class _Setup(ctypes.Structure):
    _fields_ = list(_FIELDS)


@lru_cache(maxsize=1)
def _library():
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / "shock.so"
        source = str(Path(__file__).with_name("shock.cpp"))
        flags = ["-std=c++17", "-O3", "-fPIC", "-shared"]
        subprocess.run(
            [os.environ.get("CXX", "c++"), *flags, source, "-o", str(binary)], check=True
        )
        lib = ctypes.CDLL(str(binary))
    f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.run.argtypes = [ctypes.POINTER(_Setup)] + [f] * 15
    lib.run.restype = ctypes.c_long
    return lib


def march(edges, speed, temperature, molecules, *, deuterons=None, water=None, when=(), **setup):
    """Run the shells to the end. Returns the summary, history, snapshots and final shells."""
    r, u, t, n = (np.array(x, float) for x in (edges, speed, temperature, molecules))
    shells, when = len(n), np.array(when, float)
    rho, v = water if water is not None else (np.zeros(1), np.zeros(1))
    rho, v = np.array(rho, float), np.array(v, float)
    values = {
        "k": 1.0,
        "mass": 1.0,
        "pack_v": 0.0,
        "pack_k": 1.0,
        "pack_slope": 4.0,
        "cross": 0.0,
        "wall_t": 0.0,
        "far_p": 0.0,
        "rho0": 1.0,
        "stiff": 1.0,
        "power": 7.0,
        "stretch": 1.0,
        "quadratic": 2.0,
        "linear": 0.3,
        "cfl": 0.4,
        "rebound": 1.0005,
        "table_low": 0.0,
        "table_step": 1.0,
        "wall_u": 0.0,
        "plasma": 0,
        "lograte": np.full(2, -700.0),
    } | setup
    lograte = np.array(values.pop("lograte"), float)
    values |= {"shells": shells, "history": 20000, "snapshots": len(when)}
    values |= {"cells": len(rho) if water is not None else 0, "table": len(lograte)}
    values["piston"] = int(water is None)
    s = _Setup(**values)
    snap, hist = np.zeros((max(len(when), 1), 4, shells)), np.zeros((20000, 5))
    made, top, out = np.zeros(shells), np.zeros(shells), np.zeros(12)
    d = np.zeros(shells) if deuterons is None else np.array(deuterons, float)
    flat, best = snap.ravel(), np.zeros((4, shells))
    steps = _library().run(
        ctypes.byref(s),
        r,
        u,
        t,
        n,
        d,
        rho,
        v,
        lograte,
        when,
        flat,
        best.ravel(),
        hist.ravel(),
        made,
        top,
        out,
    )
    if steps < 0:
        raise RuntimeError(f"the shells failed with code {steps}")
    return dict(zip(_OUT.split(), out, strict=True)) | {
        "steps": steps,
        "history": hist[: int(out[10])],
        "snapshots": flat.reshape(snap.shape),
        "hottest": best,
        "edges_m": r,
        "shell_fusions": made,
        "shell_peak_k": top,
        "shell_k": t,
        "water": (rho, v),
    }


def shells(count: int, center: float = 0.02, wall: float = 0.2) -> NDArray:
    """Shell edges from 0 to 1, finer near the center and near the wall."""
    x = (np.arange(count) + 0.5) / count
    return np.concatenate([[0], np.cumsum((center + x) * (wall + 1 - x))]) / np.sum(
        (center + x) * (wall + 1 - x)
    )


POWER = 7.15  # Tait equation of state of water
# Vinet curve of solid hydrogen and deuterium, measured to 109 GPa (Loubeyre and others, 1996).
PACKED_M3, PACKED_PA, PACKED_SLOPE = 25.433e-6 / sc.N_A, 0.162e9, 6.813


def bubble_shock(
    bubble: cav.Bubble,
    count: int = 400,
    *,
    steam_share: float | None = None,
    calm_pa: float = 1e6,
    size: float = 1.0,
    cells: int = 160,
    when=(),
    friction: bool = True,
    plasma: bool = True,
    **setup,
) -> dict:
    """Collapse with shells. Starts from the uniform model while the water is still calm.

    calm_pa is the highest pressure in the water at the start. steam_share replaces the share
    of steam that the uniform model leaves in the gas. Every molecule holds two deuterons.
    size scales the volume of packed molecules.
    """
    q = bubble.liquid
    ratio = max((calm_pa / (0.157 * bubble.pressure_pa)) ** (1 / 3), 1.05)
    radius = bubble.radius_m / ratio
    early = cav.moment(bubble, radius)
    if steam_share is None:
        late = cav.collapse(bubble)
        steam_share = float(late["steam_share"][late["temperature_k"].argmax()])
    molecules = early["gas"] / (1 - steam_share)
    edges = shells(count)
    n = molecules * np.diff(edges**3)
    wall = early["speed_m_s"]
    # Steady inflow around a sphere, with the pressure that drives it.
    stiff = q.density * q.sound_speed**2 / POWER
    grid = np.exp(np.log(200.0) * np.arange(cells + 1) / cells)
    x = 1 / (0.5 * (grid[1:] + grid[:-1]))
    inside = molecules * sc.k * early["temperature_k"] / (4 / 3 * math.pi * radius**3)
    push = (inside - bubble.pressure_pa) / q.density
    pressure = bubble.pressure_pa + q.density * ((push + wall**2 / 2) * x - wall**2 * x**4 / 2)
    rho = q.density * ((pressure - 1e5) / stiff + 1) ** (1 / POWER)
    logs, rates = cav._table(0.0)
    mass = bubble.gas_mass * (1 - steam_share) + q.vapor_mass * steam_share
    out = march(
        radius * edges,
        wall * edges,
        np.full(count, early["temperature_k"]),
        n,
        deuterons=np.full(count, 2.0),
        water=(rho, wall * x**2),
        when=when,
        cv=2.5,
        plasma=int(plasma),
        k=sc.k,
        mass=mass,
        pack_v=size * PACKED_M3,
        pack_k=PACKED_PA,
        pack_slope=PACKED_SLOPE,
        cross=cav.CROSS_SECTION_M2 if friction else 0.0,
        wall_t=q.temperature_k,
        far_p=bubble.pressure_pa,
        rho0=q.density,
        stiff=stiff,
        power=POWER,
        stretch=200.0,
        end=2 * bubble.radius_m * math.sqrt(q.density / bubble.pressure_pa),
        lograte=rates,
        table_low=logs[0],
        table_step=logs[1] - logs[0],
        **setup,
    )
    return out | {"steam_share": steam_share, "molecules": n, "start_radius_m": radius}


# Like the deuterium bubble of Moss, Clarke, White and Young (1995), who left out heat loss.
PUBLISHED = cav.Bubble(90e-6, 1.4e5, 137.0)
ONE = cav.CASES["1 mm bubble"]
TEN = cav.CASES["10 bar"]
RUNS = [
    ("1 mm bubble", ONE, 800, {}),
    ("1 mm bubble", ONE, 400, {}),
    ("1 mm bubble", ONE, 200, {}),
    ("1 mm bubble", ONE, 100, {}),
    ("1 mm bubble", ONE, 50, {}),
    ("1 mm bubble, earlier start", ONE, 100, {"calm_pa": 1e5}),
    ("1 mm bubble, late start", ONE, 100, {"calm_pa": 5e7}),
    ("1 mm bubble, smaller molecules", ONE, 100, {"size": 0.8}),
    ("1 mm bubble, larger molecules", ONE, 100, {"size": 1.25}),
    ("1 cm bubble", cav.CASES["1 cm bubble"], 200, {}),
    ("1 cm bubble", cav.CASES["1 cm bubble"], 100, {}),
    ("10 bar", TEN, 200, {}),
    ("10 bar", TEN, 100, {}),
    ("published bubble", PUBLISHED, 200, {"steam_share": 0.0}),
    ("published bubble", PUBLISHED, 100, {"steam_share": 0.0}),
]


def shock_row(name: str, bubble: cav.Bubble, count: int, options: dict) -> tuple:
    """One line of the table, and the bubble from center to wall at its hottest moment."""
    out = bubble_shock(bubble, count, **options)
    even = cav.collapse(bubble)

    def power(x: float) -> float:
        return math.log10(max(x, 1e-300))

    row = {
        "case": name,
        "shells": count,
        "start_radius_m": out["start_radius_m"],
        "steam_share": out["steam_share"],
        "center_peak_k": out["peak_k"],
        "fluid_peak_k": out["fluid_k"],
        "mean_peak_k": out["history"][:, 3].max(),
        "uniform_peak_k": even["temperature_k"].max(),
        "smallest_radius_m": out["smallest_radius_m"],
        "fastest_wall_m_s": out["fastest"],
        "log10_fusions": power(out["fusions"]),
        "log10_fusions_fluid": power(out["fusions"] - out["beyond"]),
        "log10_fusions_uniform": power(cav.fusions(even)),
        "energy_error": (out["energy"] + out["work"] - out["energy0"])
        / max(out["energy0"], abs(out["work"])),
    }
    names = ("distance_m", "temperature_k", "molecules_m3", "free_path_m")
    return row, [dict(zip(names, shell, strict=True)) for shell in out["hottest"].T]


MOLECULE_NM = 0.29  # width of a deuterium molecule in gas collisions


def render(profile: list[dict], uniform_k: float, path: Path) -> None:
    r, t = (np.array([row[k] for row in profile]) for k in ("distance_m", "temperature_k"))
    r = 1e9 * r
    tiny = r < MOLECULE_NM
    style = {"font.family": "DejaVu Sans", "text.color": INK, "axes.spines.top": False}
    style |= {"axes.spines.right": False, "axes.spines.left": False, "axes.edgecolor": GRID}
    with mpl.rc_context(style):
        fig = Figure(figsize=(10.4, 6.0), facecolor="white")
        fig.text(0.045, 0.92, "The shock heats only a speck at the center", size=19, weight="bold")
        fig.text(
            0.045,
            0.868,
            "Temperature inside a simulated 1 mm bubble at its hottest moment (kelvin).",
            size=11.5,
            color=MUTED,
        )
        ax = fig.add_axes([0.13, 0.14, 0.82, 0.66])
        ax.axvspan(r[0], MOLECULE_NM, color=GRID, alpha=0.55, lw=0)
        ax.plot((r[0], r[-1]), (uniform_k, uniform_k), color=MUTED, lw=1.2, ls=(0, (4, 3)))
        ax.plot(r[~tiny], t[~tiny], color=BLUE, lw=2.4)
        joined = np.append(np.flatnonzero(tiny), tiny.sum())
        ax.plot(r[joined], t[joined], color=BLUE, lw=2.4, ls=(0, (2, 1.4)))
        label = {"textcoords": "offset points", "size": 10.5}
        middle = math.sqrt(r[0] * MOLECULE_NM)
        ax.annotate(
            "Within one\nmolecule's width",
            (middle, 7e4),
            xytext=(0, 0),
            ha="center",
            va="center",
            color=INK,
            **label,
        )
        ax.annotate(
            f"All gas heated equally: {round(uniform_k, -2):,.0f}",
            (1.2 * MOLECULE_NM, uniform_k),
            xytext=(0, -17),
            color=MUTED,
            **label,
        )
        ax.annotate("Water wall", (r[-1], t[-1]), xytext=(-12, 0), ha="right", va="center", **label)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(r[0], 1.05 * r[-1])
        ax.set_ylim(200, 2.5e7)
        ax.set_yticks(
            [1e3, 1e4, 1e5, 1e6, 1e7],
            ["1,000", "10,000", "100,000", "1 million", "10 million"],
            color=MUTED,
        )
        ax.set_xticks([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1,000"], color=MUTED)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_xlabel("Distance from the center (nanometers), logarithmic scale", color=MUTED)
        ax.xaxis.labelpad = 8
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, lw=0.8)
        ax.tick_params(length=0, pad=8)
        fig.savefig(path, dpi=165)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="python -m cf.energy.shock", description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/cavitation"))
    parser.add_argument("--jobs", type=int, default=3)
    args = parser.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.jobs) as pool:
        rows, profiles = zip(*pool.map(shock_row, *zip(*RUNS, strict=True)), strict=True)
    study.save_csv(args.out / "shock.csv", list(rows))
    study.save_csv(args.out / "shock_profile.csv", profiles[0])
    render(profiles[0], rows[0]["uniform_peak_k"], args.out / "shock.png")


if __name__ == "__main__":
    main()
