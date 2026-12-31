"""Cells holding one D pair at a chosen spacing, and their electronic energies.

Each cell is body-centred tetragonal with one metal atom, or none, and one D pair along c.
The shape c/a = 1 gives a bcc metal lattice and √2 gives fcc. Lengths in Å, energies in eV.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile
import threading
from dataclasses import asdict, dataclass
from itertools import product
from pathlib import Path

import numpy as np
from ase import Atoms

from .. import qe

EV_A3_GPA = 1 / 160.21766208
# Shortest allowed contacts. Closer cells are rejected before any calculation.
METAL_D, METAL_METAL = 0.9, 1.9


@dataclass(frozen=True)
class Point:
    """One structure. host is a metal symbol or "" for deuterium alone."""

    host: str
    spacing: float
    volume: float  # per primitive cell
    ratio: float  # c/a
    x: float = 0.0  # pair centre, in units of a, a and c
    y: float = 0.0
    z: float = 0.0

    def atoms(self) -> Atoms:
        a = (2 * self.volume / self.ratio) ** (1 / 3)
        c = a * self.ratio
        cell = np.array([[-a, a, c], [a, -a, c], [a, a, -c]]) / 2
        mid = np.array([self.x * a, self.y * a, self.z * c])
        half = np.array([0, 0, self.spacing / 2])
        metal = [self.host] if self.host else []
        places = [[0.0, 0.0, 0.0]] * len(metal) + [mid - half, mid + half]
        return Atoms([*metal, "H", "H"], positions=places, cell=cell, pbc=True)


_IMAGES = np.array(list(product(range(-3, 4), repeat=3)))


def allowed(p: Point) -> bool:
    """True if the chosen pair is the closest one and no atoms overlap."""
    atoms = p.atoms()
    x, metal = atoms.positions, atoms.numbers != 1
    shifts = _IMAGES @ atoms.cell.array
    d = np.linalg.norm(x[:, None, None] - x[None, :, None] - shifts, axis=-1)
    d[np.arange(len(x)), np.arange(len(x)), len(shifts) // 2] = np.inf  # an atom and itself
    if metal.any():
        if d[np.ix_(metal, metal)].min() < METAL_METAL or d[np.ix_(metal, ~metal)].min() < METAL_D:
            return False
    return bool(d[np.ix_(~metal, ~metal)].min() > p.spacing - 1e-6)


ENERGY = re.compile(r"^!\s+total energy\s+=\s+(\S+) Ry", re.M)
FLAGS = re.compile(r"CF FP invalid=(\d) divide_by_zero=(\d) overflow=(\d)")


def read_log(text: str) -> float:
    """Converged free energy in eV. Underflow alone is accepted, as in docs/refined.md."""
    energy, flags = ENERGY.search(text), FLAGS.search(text)
    if "convergence has been achieved" not in text or not energy:
        raise RuntimeError("electronic calculation did not converge")
    if flags and any(map(int, flags.groups())):
        raise RuntimeError("floating-point fault in the electronic calculation")
    return float(energy[1]) * qe.RY_EV


FORCE = re.compile(r"^\s+atom\s+\d+ type\s+\d+\s+force =\s+(\S+)\s+(\S+)\s+(\S+)", re.M)
STRESS = re.compile(r"total\s+stress\s+\(Ry/bohr\*\*3\).*\n((?:.*\n){3})")


def read_slopes(text: str, count: int):
    """Total forces in eV/Å and the stress in eV/Å³ with the sign of ASE, positive in tension."""
    forces = np.array(FORCE.findall(text)[:count], float) * qe.RY_EV / qe.BOHR_A
    table = STRESS.search(text)
    if forces.shape != (count, 3) or not table:
        raise RuntimeError("forces or stress are missing")
    rows = [line.split()[:3] for line in table[1].splitlines()]
    return forces, -np.array(rows, float) * qe.RY_EV / qe.BOHR_A**3


@dataclass(frozen=True)
class Settings:
    mesh: int | tuple[int, int, int] = 3
    cutoff_ry: int = 32
    density_ry: int = 260
    sigma_ev: float = 0.2


class Engine:
    """Electronic energies from pw.x, kept in a CSV file as soon as each one finishes."""

    FIELDS = ("key", "label", "energy_ev", "volume_a3", "settings", "structure")

    def __init__(self, exe, pseudo, cache, work=None):
        self.exe, self.pseudo = Path(exe).absolute(), Path(pseudo).absolute()
        self.cache, self.work = Path(cache), work
        self.lock, self.solved, self.known = threading.Lock(), 0, {}
        self.sloped = None  # read when first needed
        if self.cache.exists():
            with self.cache.open(newline="") as stream:
                self.known = {r["key"]: float(r["energy_ev"]) for r in csv.DictReader(stream)}
        else:
            self.cache.parent.mkdir(parents=True, exist_ok=True)
            self.cache.write_text(",".join(self.FIELDS) + "\n")

    def _input(self, atoms, settings, *, isolated=False, kpoints=None, forces=False):
        uneven = not isinstance(settings.mesh, int)
        text = qe.input_text(
            atoms,
            1 if uneven else settings.mesh,
            settings.sigma_ev,
            settings.cutoff_ry,
            settings.density_ry,
            offset=0 if isolated else 1,
        )
        if uneven or kpoints:
            card = kpoints or "K_POINTS automatic\n{} {} {} 1 1 1\n".format(*settings.mesh)
            text = text[: text.index("K_POINTS")] + card
        if forces:
            return text.replace("disk_io='low'", "tprnfor=.true., tstress=.true., disk_io='none'")
        text = text.replace("conv_thr=1.d-7", "conv_thr=1.d-5")
        return text.replace("disk_io='low'", "disk_io='none'")

    def _run(self, atoms, text) -> str:
        with tempfile.TemporaryDirectory(dir=self.work) as folder:
            folder = Path(folder)
            (folder / "pseudo").mkdir()
            for s in set(atoms.get_chemical_symbols()):
                source = self.pseudo / qe.upf(s)
                if hashlib.sha256(source.read_bytes()).hexdigest() != qe.DIGESTS[s]:
                    raise ValueError(f"unexpected pseudopotential for {s}")
                shutil.copyfile(source, folder / "pseudo" / qe.upf(s))
            (folder / "pw.in").write_text(text)
            try:
                qe.run_one(folder, self.exe)
            except subprocess.CalledProcessError:
                pass  # this build reports floating-point flags in its status; read_log decides
            return (folder / "pw.log").read_text()

    def energy(
        self, atoms: Atoms, settings=Settings(), *, label="", isolated=False, kpoints=None
    ) -> float:
        """Energy of a cell. `kpoints` replaces the mesh with another K_POINTS card."""
        text = self._input(atoms, settings, isolated=isolated, kpoints=kpoints)
        key = hashlib.sha256(text.encode()).hexdigest()[:20]
        with self.lock:
            if key in self.known:
                return self.known[key]
        value = read_log(self._run(atoms, text))
        if not math.isfinite(value):
            raise ArithmeticError("nonfinite energy")
        row = (key, label, f"{value:.6f}", f"{atoms.get_volume():.6f}")
        with self.lock, self.cache.open("a", newline="") as stream:
            csv.writer(stream, lineterminator="\n").writerow(
                (*row, json.dumps(asdict(settings)), json.dumps(_plain(atoms)))
            )
            self.known[key] = value
            self.solved += 1
        return value

    def slopes(self, atoms: Atoms, settings=Settings(), *, label=""):
        """Energy in eV, forces in eV/Å and stress in eV/Å³, kept in a file of JSON lines."""
        path = self.cache.with_suffix(".jsonl")
        text = self._input(atoms, settings, forces=True)
        key = hashlib.sha256(text.encode()).hexdigest()[:20]
        with self.lock:
            if self.sloped is None:
                lines = path.read_text().splitlines() if path.exists() else []
                self.sloped = {r["key"]: r for r in map(json.loads, lines)}
            r = self.sloped.get(key)
        if r is None:
            log = self._run(atoms, text)
            energy, (forces, stress) = read_log(log), read_slopes(log, len(atoms))
            r = {
                "key": key,
                "label": label,
                "energy_ev": round(energy, 6),
                "volume_a3": round(atoms.get_volume(), 6),
                "forces_ev_a": np.round(forces, 6).tolist(),
                "stress_ev_a3": np.round(stress, 8).tolist(),
                "settings": asdict(settings),
                "structure": _plain(atoms),
            }
            with self.lock, path.open("a") as stream:
                stream.write(json.dumps(r) + "\n")
                self.sloped[key] = r
                self.solved += 1
        return r["energy_ev"], np.array(r["forces_ev_a"]), np.array(r["stress_ev_a3"])


def _plain(atoms):
    return {
        "symbols": atoms.get_chemical_symbols(),
        "cell": np.round(atoms.cell.array, 6).tolist(),
        "positions": np.round(atoms.positions, 6).tolist(),
    }


def read_energies(*paths):
    """Every distinct calculated pair cell as host, spacing, volume, energy and atoms.

    Searches running side by side can calculate the same cell twice. It counts once.
    """
    rows, seen = [], set()
    for path in paths:
        if not Path(path).exists():
            continue
        with Path(path).open(newline="") as stream:
            for r in csv.DictReader(stream):
                s = json.loads(r["structure"])
                if r["label"] == "zero" or s["symbols"][-2:] != ["H", "H"] or r["key"] in seen:
                    continue
                seen.add(r["key"])
                pair = np.subtract(*s["positions"][-2:])
                rows.append(
                    {
                        "host": s["symbols"][0] if len(s["symbols"]) == 3 else "",
                        "spacing": round(float(np.linalg.norm(pair)), 4),
                        "volume": float(r["volume_a3"]),
                        "energy": float(r["energy_ev"]),
                        "structure": s,
                    }
                )
    return rows


def best_known(rows, host, spacing, pressure=0.0):
    """Lowest E + PV among calculated cells, as (enthalpy, Point, number of cells)."""
    same = [r for r in rows if r["host"] == host and abs(r["spacing"] - spacing) < 1e-3]
    if not same:
        raise ValueError(f"no calculated cell for {host or 'D'} at {spacing} Å")
    r = min(same, key=lambda r: r["energy"] + pressure * EV_A3_GPA * r["volume"])
    cell, x = np.array(r["structure"]["cell"]), np.array(r["structure"]["positions"])
    a, c = 2 * abs(cell[0, 0]), 2 * abs(cell[0, 2])
    middle = (x[-2] + x[-1]) / 2 / (a, a, c)
    p = Point(
        host, spacing, r["volume"], float(round(c / a, 6)), *(float(round(m, 6)) for m in middle)
    )
    return r["energy"] + pressure * EV_A3_GPA * r["volume"], p, len(same)
