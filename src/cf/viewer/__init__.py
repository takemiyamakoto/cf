"""Build a self-contained 3D page from the calculated crystal trajectories.

The page plays back archived physics and contains no model of its own. Each pair
follows the density matrix on its latest electronic surface. Rates and gains come
from the refined archive, and a trajectory that disagrees with it is an error.
The motion of all other atoms and the electron density come from `cf.viewer.lattice`.
"""

from __future__ import annotations

import argparse
import base64
import csv
import json
import math
import zlib
from importlib.resources import files
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

from .. import (
    approach,
    crystals,
    dynamics,
    extended_replay,
    inner,
    nonlinear,
    refined_nuclear,
    refined_replay,
    study,
)
from . import lattice

FRAMES_PER_CYCLE = 20
# Evenly spaced standard-normal scores. A near-Gaussian density has nearly
# linear quantiles in this variable, so few nodes describe it accurately.
SCORES = np.linspace(-3.72, 3.72, 17)
MARK = "__CF_DATA__"
LABELS = {
    "PdD": ("PdD", "Palladium deuteride"),
    "PdD075": ("PdD0.75", "Palladium deuteride, one deuterium site in four empty"),
    "TiD2": ("TiD2", "Titanium deuteride, cubic"),
    "TiD2_tet": ("TiD2", "Titanium deuteride, tetragonal"),
    "TiD2_v2_1": ("TiD1.5", "Titanium deuteride, empty sites along an edge"),
    "TiD2_v2_2": ("TiD1.5", "Titanium deuteride, empty sites across a face"),
    "TiD2_v2_3": ("TiD1.5", "Titanium deuteride, empty sites across the body"),
    "ZrD2": ("ZrD2", "Zirconium deuteride, tetragonal"),
    "ZrD15": ("ZrD1.5", "Zirconium deuteride, one deuterium site in four empty"),
    "YD2": ("YD2", "Yttrium deuteride"),
}


def density_history(spectrum, drive, trace):
    """Yield (step, density matrix) for every recorded time of `trace`.

    `propagate` keeps only observables. This repeats its split steps with the
    recorded forces and requires the same mean separation and final state.
    """
    e = spectrum.energies_ev
    dt = float(trace.times_fs[1])
    x = (spectrum.psi * spectrum.x_a) @ spectrum.psi.T * spectrum.dx_a
    pop, decay = dynamics._bath(e, drive, dt / 2)
    rot = np.exp(-0.5j * dt * (e - e[0]) / dynamics.HBAR)
    free = decay * rot[:, None] * rot.conj()[None, :]
    idx = np.diag_indices(len(e))
    rho = np.diag(dynamics.gibbs(e, drive.temperature_k)).astype(complex)

    def half_step(rho):
        occupations = pop @ rho.diagonal().real
        rho = rho * free
        rho[idx] = occupations
        return rho

    for i, force in enumerate(trace.force_ev_a):
        if i:
            rho = half_step(rho)
            if force:
                kick = dynamics._kick(np.diag(x, 1), force * dt / dynamics.HBAR)
                rho = kick @ rho @ kick.conj().T
                rho = (rho + rho.conj().T) * 0.5
            rho = half_step(rho)
        if abs(np.sum(x * rho.real) - trace.mean_a[i]) > 1e-9:
            raise ArithmeticError("replayed density disagrees with the driven trajectory")
        yield i, rho
    if np.max(abs(rho - trace.rho)) > 1e-10:
        raise ArithmeticError("replayed final state disagrees with the driven trajectory")


def quantiles(spectrum, rho):
    """Separations in Å below which the pair is found with probability Φ(score)."""
    density = np.maximum(((rho.real @ spectrum.psi) * spectrum.psi).sum(axis=0), 0.0)
    steps = (density[1:] + density[:-1]) / 2
    cdf = np.concatenate(([0.0], np.cumsum(steps)))
    return np.interp(ndtr(SCORES), cdf / cdf[-1], spectrum.x_a)


def _pack(values, dtype):
    """Scale to the full signed range. Return the scale and base64 integers."""
    values = np.asarray(values, float)
    top = np.iinfo(dtype).max
    scale = float(np.max(np.abs(values))) / top or 1.0
    raw = np.rint(values / scale).astype(np.dtype(dtype).newbyteorder("<"))
    return {"scale": scale, "data": base64.b64encode(raw.tobytes()).decode("ascii")}


def _deflate(raw):
    return base64.b64encode(zlib.compress(raw.tobytes(), 9)).decode("ascii")


def lattice_record(job):
    """Sampled vibrations and electron density of one crystal, and the blur of its pairs."""
    name, c, forces, density = job
    with threadpool_limits(limits=1):
        v = lattice.vibrations(c, forces)
    # One byte per number, scaled to the largest movement in each mode.
    moves = np.stack((v["moves"].real, v["moves"].imag), axis=-1)
    sizes = abs(moves).max(axis=(2, 3, 4))
    raw = np.rint(127 * moves / sizes[:, :, None, None, None]).astype(np.int8)
    record = {
        "name": name,
        "energy_mev": (1000 * v["energies_ev"]).round(3).tolist(),
        "size_a": sizes.round(7).tolist(),
        "moves": base64.b64encode(raw.tobytes()).decode("ascii"),
        "density": _deflate(lattice.density_bytes(c, density)),
        "spread_metal_a": round(v["spread_metal_a"], 5),
        "spread_d_a": round(v["spread_d_a"], 5),
    }
    pairs = [bond for bond, _ in approach.orbits(c)]
    blur = {
        f"{name}_{i}-{j}": np.round(lattice.pair_blur(c, (i, j), v["covariance"]), 5).tolist()
        for i, j in pairs
    }
    return record, blur


def path_record(job):
    """All four pulse phases on one electronic surface, checked against the archive."""
    name, record, rows = job
    plan, mesh = study.Plan(), nonlinear.Mesh()
    with threadpool_limits(limits=1):
        spectrum, _, _ = nonlinear.spectrum(inner.Surface(record), mesh)
        gap = float(spectrum.energies_ev[1] - spectrum.energies_ev[0])
        steps = mesh.steps_for_gap(gap)
        stride, rest = divmod(steps, FRAMES_PER_CYCLE)
        if rest:
            raise ValueError("frames must fall on calculated time steps")
        runs, shifts, means, forces = [], [], [], []
        for phase in plan.phases_deg:
            drive = dynamics.Drive(
                temperature_k=plan.drive_temperature_k,
                phase_deg=phase,
                coupling=plan.couplings[0],
                steps_per_cycle=steps,
                relaxation_fs=plan.relaxation_fs,
                dephasing_fs=plan.dephasing_fs,
            )
            trace = dynamics.propagate(spectrum, drive)
            row = rows[phase]
            for ours, field in (
                (trace.times_fs[-1], "duration_fs"),
                (trace.positive_work_ev, "positive_work_ev"),
            ):
                if not math.isclose(ours, float(row[field]), rel_tol=1e-6):
                    raise ArithmeticError(f"{name} disagrees with the archived {field}")
            frames = [
                quantiles(spectrum, rho)
                for i, rho in density_history(spectrum, drive, trace)
                if i % stride == 0
            ]
            rest_state = frames[0]
            shifts.append(np.array(frames) - rest_state)
            means.append(trace.mean_a[::stride] - trace.mean_a[0])
            forces.append(trace.force_ev_a[::stride])
            runs.append(
                {
                    "phase": phase,
                    "duration_fs": float(row["duration_fs"]),
                    "work_ev": float(row["positive_work_ev"]),
                    "log10_rate_s": float(row["log10_rate_s"]),
                    "log10_gain": float(row["log10_gain"]),
                    "log10_events": float(row["log10_events"]),
                    "closest_a": float(np.min(np.array(frames)[:, 0])),
                }
            )
    return {
        "name": name,
        "material": record["material"],
        "strain": record["strain"],
        "pair": record["pair"],
        "gap_mev": 1000 * gap,
        "mean_a": float(trace.mean_a[0]),
        "rest_a": rest_state.round(6).tolist(),
        "frames": len(frames),
        "shift": _pack(shifts, np.int8),
        "mean": _pack(means, np.int16),
        "force": _pack(forces, np.int16),
        "runs": runs,
    }


def structures(waves):
    """Unstrained cells, nearest D–D links and the widest-stretch displacement pattern."""
    patterns = {s["material"]: s for s in json.loads(Path(waves).read_text())["structures"]}
    result = []
    for c in study.structure_set(study.Plan()):
        best = patterns[c.name]
        sites = np.flatnonzero(c.atoms.numbers == 1).tolist()
        fractional = c.atoms.get_scaled_positions()
        if best["sites"] != sites or not np.allclose(best["positions_frac"], fractional[sites]):
            raise ValueError(f"displacement pattern does not match {c.name}")
        formula, title = LABELS[c.name]
        result.append(
            {
                "name": c.name,
                "formula": formula,
                "title": title,
                "cell": c.atoms.cell.array.round(8).tolist(),
                "symbols": ["D" if s == "H" else s for s in c.atoms.get_chemical_symbols()],
                "frac": fractional.round(8).tolist(),
                "links": [[b.i, b.j, *b.shift] for b in crystals.shells(c)[0].bonds],
                "wave": {
                    "q": best["q"],
                    "sites": sites,
                    "re": np.round(best["polarization_real"], 6).tolist(),
                    "im": np.round(best["polarization_imag"], 6).tolist(),
                    "ratio": best["max_rms_ratio"],
                },
            }
        )
    return result


def latest(root):
    """The largest completed momentum mesh and finest quadrature on every path."""
    best = {}
    for name, mesh, grid, record in refined_replay.surfaces(root):
        rank = mesh, refined_replay.GRIDS.index(grid)
        if name not in best or rank > best[name][0]:
            best[name] = rank, record
    order = [p[0] for p in approach.paths()]
    if best.keys() != set(order):
        raise ValueError("missing electronic paths")
    return [(name, *best[name]) for name in order]


def collect(
    root="results/refined",
    waves="results/reference/waves.json",
    source="results/lattice",
    jobs=1,
):
    root = Path(root)
    chosen = latest(root)
    wanted = {name: (str(m), refined_replay.GRIDS[g]) for name, (m, g), _ in chosen}
    rows = {name: {} for name in wanted}
    with (root / "driven.csv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            if (
                row["case"] == refined_nuclear.LARGEST.name
                and (row["mesh"], row["quadrature"]) == wanted[row["path"]]
            ):
                rows[row["path"]][float(row["phase_deg"])] = row
    jobs_list = [(name, record, rows[name]) for name, _, record in chosen]
    meshes = sorted({m for _, (m, _), _ in chosen})
    solids = inner._map(lattice_record, list(lattice.load(source)), jobs)
    blur = {name: value for _, pairs in solids for name, value in pairs.items()}
    trajectories = inner._map(path_record, jobs_list, jobs)
    for record in trajectories:
        record["blur_a"] = blur[record["name"]]
    return {
        "scores": SCORES.tolist(),
        "frames_per_cycle": FRAMES_PER_CYCLE,
        "meshes": meshes,
        "nuclear_radius_a": extended_replay.RADIUS * 1e-5,
        "fusion_ev": dynamics.FUSION_EV,
        "structures": structures(waves),
        "lattice": {
            "q": lattice.PAGE_Q.tolist(),
            "grid": lattice.GRID,
            "density_range": lattice.DENSITY_RANGE,
            "crystals": [record for record, _ in solids],
        },
        "paths": trajectories,
    }


def render(data):
    page = files(__package__).joinpath("page.html").read_text("utf-8")
    if page.count(MARK) != 1:
        raise ValueError("the page needs exactly one data marker")
    text = json.dumps(data, separators=(",", ":"), allow_nan=False)
    return page.replace(MARK, text.replace("<", "\\u003c"))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m cf.viewer", description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("results/refined"))
    parser.add_argument("--waves", type=Path, default=Path("results/reference/waves.json"))
    parser.add_argument("--lattice", type=Path, default=Path("results/lattice"))
    parser.add_argument("--out", type=Path, default=Path("run/viewer.html"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args(argv)
    page = render(collect(args.root, args.waves, args.lattice, args.jobs))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(page, encoding="utf-8")
    print(f"{args.out}  {len(page.encode()) / 1e6:.2f} MB")
