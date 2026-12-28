"""Reproducible scenario enumeration. No material fitting or optimizer training."""

from __future__ import annotations

import csv
import hashlib
import json
import math
import platform
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from importlib.metadata import version
from importlib.resources import files
from itertools import product
from pathlib import Path

import numpy as np
from scipy.constants import eV, k
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from . import beam, crystals, dynamics, molecule, pair
from .dynamics import FUSION_EV, LN10, Drive


@dataclass(frozen=True)
class Plan:
    materials: tuple[str, ...] = ()
    vacancies: bool = True
    strains: tuple[float, ...] = (-0.02, 0.0, 0.02)
    screening_a: tuple[float, ...] = (0.20, 0.40, 0.60)
    temperatures_k: tuple[float, ...] = (100.0, 300.0)
    phases_deg: tuple[float, ...] = (0.0, 90.0, 180.0, 270.0)
    couplings: tuple[float, ...] = (0.04,)
    drive_temperature_k: float = 300.0
    levels: int = 40
    dx_a: float = 0.003
    steps_per_cycle: int = 40
    cutoff_a: float = 4.2
    relaxation_fs: float = 1000.0
    dephasing_fs: float = 500.0
    efficiency: float = 1.0
    overhead_ev: float = 0.0

    def __post_init__(self):
        if len(set(self.materials)) != len(self.materials):
            raise ValueError("duplicate material")
        if type(self.levels) is not int or not 4 <= self.levels <= 512:
            raise ValueError("use 4 to 512 levels")
        Drive(
            temperature_k=self.drive_temperature_k,
            steps_per_cycle=self.steps_per_cycle,
            relaxation_fs=self.relaxation_fs,
            dephasing_fs=self.dephasing_fs,
        )
        for name in ("strains", "screening_a", "temperatures_k", "phases_deg", "couplings"):
            values = getattr(self, name)
            if not values or len(values) != len(set(values)) or not np.isfinite(values).all():
                raise ValueError("empty, duplicate or nonfinite " + name)
        if (
            min(self.couplings) < 1e-5
            or max(self.couplings) > 0.25
            or self.levels < 4
            or self.drive_temperature_k not in self.temperatures_k
        ):
            raise ValueError("use couplings in [1e-5, 0.25] and include the drive temperature")
        if min(self.strains) <= -1 or min(self.temperatures_k) < 0 or min(self.screening_a) <= 0:
            raise ValueError("invalid grid")
        if not 0 < self.cutoff_a <= 10 or not (0 < self.efficiency <= 1 and self.overhead_ev >= 0):
            raise ValueError("invalid cutoff or budget")
        if not np.isfinite([self.relaxation_fs, self.dephasing_fs, self.overhead_ev]).all():
            raise ValueError("nonfinite plan")

    @classmethod
    def quick(cls):
        return cls(
            materials=("PdD", "TiD2"),
            vacancies=False,
            strains=(0.0,),
            screening_a=(0.4,),
            phases_deg=(0.0, 180.0),
            levels=32,
            dx_a=0.004,
            steps_per_cycle=32,
        )


def structure_set(plan):
    choices = crystals.catalog()
    if plan.vacancies:
        for variant in crystals.vacancy_orderings(choices["TiD2"], 2):
            c = variant.crystal
            choices[c.name] = c
    if set(plan.materials) - choices.keys():
        raise ValueError(f"unknown material. Choose from {list(choices)}")
    return [choices[name] for name in plan.materials] if plan.materials else list(choices.values())


def logsum10(values):
    return float(logsumexp(np.asarray(values) * LN10) / LN10)


def incremental(summary, baseline):
    """Subtract the passive yield in an identical window, preserving the sign."""
    delta = summary["log10_events"] - baseline
    result = {
        "log10_thermal_events": baseline,
        "log10_rate_boost": delta,
        "increment_sign": int(np.sign(delta)),
        "log10_abs_incremental_gain": None,
    }
    if delta and summary["log10_gain"] is not None:
        larger = summary["log10_gain"] - min(delta, 0.0)
        result["log10_abs_incremental_gain"] = larger + math.log10(-math.expm1(-abs(delta) * LN10))
    return result


def thermal_tail(s, temp):
    if temp == 0:
        return 0.0
    weights = s.log10_rates - (s.energies_ev - s.energies_ev[0]) * eV / (temp * k * LN10)
    return 10.0 ** (logsum10(weights[-max(2, len(weights) // 8) :]) - logsum10(weights))


def _scenario(item, *, solver=pair.solve):
    plan, crystal, strain, screen = item
    with threadpool_limits(limits=1):
        c = crystal.strained(strain)
        shells = crystals.shells(c, plan.cutoff_a)
        if not shells:
            raise ValueError(f"no D-D shells within cutoff for {c.name}")
        nearest = shells[0]
        base = {
            "material": c.name,
            "strain": strain,
            "screening_a": screen,
            "distance_a": nearest.distance_a,
            "quantum_mev": c.quantum_mev,
            "pairs_cell": nearest.pairs_per_cell,
            "volume_a3": c.atoms.get_volume(),
            "density_d_m3": c.density_d_m3,
        }
        terms = {t: [] for t in plan.temperatures_k}
        tail = {t: [] for t in plan.temperatures_k}
        for i, shell in enumerate(shells):
            s = solver(shell.distance_a, c.quantum_mev, screen, levels=plan.levels, dx_a=plan.dx_a)
            if i == 0:
                first = s
            for temp, temp_terms in terms.items():
                # Independent radial bond contributions per unit volume.
                log_pairs_cm3 = math.log10(shell.pairs_per_cell * 1.0e24 / c.atoms.get_volume())
                temp_terms.append(pair.thermal_log10_rate(s, temp) + log_pairs_cm3)
                tail[temp].append(thermal_tail(s, temp))
        thermal = []
        for temp, values in terms.items():
            log_total = logsum10(values)
            thermal.append(
                dict(
                    **base,
                    temperature_k=temp,
                    shells=len(shells),
                    log10_rate_s_cm3=log_total,
                    log10_power_w_cm3=log_total + math.log10(FUSION_EV * eV),
                    first_shell_fraction=10.0 ** (values[0] - log_total),
                    edge_contact_fraction=float(
                        np.dot(10.0 ** (np.array(values) - log_total), tail[temp])
                    ),
                )
            )
        driven = []
        for coupling, phase in product(plan.couplings, plan.phases_deg):
            cfg = Drive(
                temperature_k=plan.drive_temperature_k,
                coupling=coupling,
                phase_deg=phase,
                steps_per_cycle=plan.steps_per_cycle,
                relaxation_fs=plan.relaxation_fs,
                dephasing_fs=plan.dephasing_fs,
            )
            trace = dynamics.propagate(first, cfg)
            summary = trace.summary(plan.efficiency, plan.overhead_ev)
            baseline = pair.thermal_log10_rate(first, cfg.temperature_k) + math.log10(
                summary["duration_fs"] * 1e-15
            )
            summary.update(incremental(summary, baseline))
            driven.append(
                dict(
                    **base,
                    temperature_k=cfg.temperature_k,
                    coupling=coupling,
                    phase_deg=phase,
                    **summary,
                )
            )
        return thermal, driven


def save_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def save_json(path, data):
    Path(path).write_text(
        json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8"
    )


def scan(plan, directory, jobs=1, progress=False):
    """Sweep all requested parameter combinations in deterministic order."""
    cases = list(product([plan], structure_set(plan), plan.strains, plan.screening_a))
    thermal, driven = [], []

    def collect(iterator):
        for i, (t, d) in enumerate(iterator, 1):
            thermal.extend(t)
            driven.extend(d)
            if progress:
                print(
                    f"{i}/{len(cases)}  {d[0]['material']}  strain={d[0]['strain']:+.2f}  screening={d[0]['screening_a']} Å",
                    flush=True,
                )

    if jobs == 1:
        collect(map(_scenario, cases))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            collect(pool.map(_scenario, cases))
    out = Path(directory)
    out.mkdir(parents=True, exist_ok=True)
    save_csv(out / "thermal.csv", thermal)
    save_csv(out / "driven.csv", driven)
    save_json(out / "beam.json", beam.benchmark())
    save_json(out / "molecule.json", molecule.benchmark())
    increases = [r for r in driven if r["increment_sign"] == 1]
    best = max(driven, key=lambda d: d["log10_gain"])
    summary = {
        "plan": asdict(plan),
        "n_structures": len({d["material"] for d in driven}),
        "cases": len(cases),
        "thermal_rows": len(thermal),
        "driven_rows": len(driven),
        "materials_sha256": hashlib.sha256(
            files("cf").joinpath("materials.json").read_bytes()
        ).hexdigest(),
        "python": platform.python_version(),
        "versions": {p: version(p) for p in ("ase", "numpy", "scipy", "threadpoolctl", "spglib")},
        "best_model_gain": best,
        "best_incremental_gain": max(
            increases, key=lambda r: r["log10_abs_incremental_gain"], default=None
        ),
        "max_subspace_bound_log10": max(d["log10_subspace_gain_bound"] for d in driven),
        "max_thermal": max(thermal, key=lambda t: t["log10_power_w_cm3"]),
        "max_balance_error_ev": max(d["balance_error_ev"] for d in driven),
        "max_thermal_edge_fraction": max(t["edge_contact_fraction"] for t in thermal),
        "max_driven_edge_fraction": max(d["max_edge_contact_fraction"] for d in driven),
        "model_cases_at_or_above_parity": sum(d["log10_gain"] >= 0 for d in driven),
        "scope": "Reduced model. No inference of stability, validated fusion yield or net electricity.",
    }
    save_json(out / "summary.json", summary)
    return summary
