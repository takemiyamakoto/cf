"""Convergence, phase averaging and sensitivity tests around one scan maximum."""

from __future__ import annotations

import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.stats import qmc
from threadpoolctl import threadpool_limits

from . import dynamics, pair
from .dynamics import Drive
from .study import Plan, incremental, logsum10, save_csv, save_json, structure_set

# Intervals are hypotheses, without probabilities or implied measurement error.
RANGES = {
    "quantum_scale": (0.85, 1.15),
    "screening_a": (0.20, 0.60),
    "strain": (-0.02, 0.02),
    "temperature_k": (100.0, 300.0),
    "relaxation_fs": (250.0, 2000.0),
    "dephasing_fs": (100.0, 1000.0),
    "detuning": (-0.1, 0.1),
    "coupling": (0.02, 0.06),
    "phase_deg": (0.0, 360.0),
}


def _evaluate(case):
    args = case.copy()
    levels, dx = args.pop("levels"), args.pop("dx_a")
    distance, quantum, screening = (
        args.pop(key) for key in ("distance_a", "quantum_mev", "screening_a")
    )
    efficiency, overhead = args.pop("efficiency"), args.pop("overhead_ev")
    args.pop("material")
    args.pop("strain")
    args.pop("label")
    with threadpool_limits(limits=1):
        s = pair.solve(distance, quantum, screening, levels=levels, dx_a=dx)
        drive = Drive(**args)
        trace = dynamics.propagate(s, drive)
        report = trace.summary(efficiency, overhead)
        passive = pair.thermal_log10_rate(s, drive.temperature_k) + math.log10(
            report["duration_fs"] * 1e-15
        )
    return {**case, **report, **incremental(report, passive)}


def _inputs(summary, exponent):
    from .crystals import shells

    plan = Plan(**summary["plan"])
    best = summary["best_model_gain"]
    keys = (
        "material",
        "strain",
        "distance_a",
        "quantum_mev",
        "screening_a",
        "temperature_k",
        "phase_deg",
        "coupling",
    )
    base = {key: best[key] for key in keys}
    for key in (
        "efficiency",
        "overhead_ev",
        "relaxation_fs",
        "dephasing_fs",
        "steps_per_cycle",
        "levels",
        "dx_a",
    ):
        base[key] = getattr(plan, key)
    base["detuning"] = 0.0
    larger = max(64, plan.levels + 16)
    finer = plan.dx_a / 2
    faster = 2 * plan.steps_per_cycle
    if larger > 512 or finer < 0.0001 or faster * 2 > 4096:
        raise ValueError("refinement would exceed the supported basis, radial mesh or time grid")
    for label, edits in (
        ("reference", {}),
        ("radial", dict(dx_a=finer)),
        ("basis", dict(levels=larger)),
        ("time", dict(steps_per_cycle=faster)),
        ("joint", dict(levels=larger, dx_a=finer, steps_per_cycle=2 * faster)),
    ):
        yield {**base, **edits, "label": label}
    for phase in np.arange(16) * 22.5:
        yield {**base, "phase_deg": float(phase), "label": "phase"}
    # Reuse this design across hosts so material contrasts have paired inputs.
    design = qmc.Sobol(d=len(RANGES), scramble=True, seed=1441).random_base2(exponent)
    columns = list(RANGES)
    values = qmc.scale(design, *zip(*RANGES.values()))
    from_catalog = {c.name: c for c in structure_set(Plan())}
    for name in dict.fromkeys([best["material"], "TiD2"]):
        c = from_catalog[name]
        d0 = shells(c)[0].distance_a
        for sample in values:
            changes = dict(zip(columns, map(float, sample)))
            changes["distance_a"] = d0 * (1 + changes["strain"])
            changes["quantum_mev"] = c.quantum_mev * changes.pop("quantum_scale")
            yield {
                **base,
                **changes,
                "material": name,
                "levels": max(48, plan.levels),
                "label": "sensitivity",
            }


def audit(directory, jobs=1, exponent=5):
    """Re-run the best input separately, checking numerical and physical choices."""
    if not 0 <= exponent <= 12:
        raise ValueError("use an exponent between 0 and 12")
    path = Path(directory)
    summary = json.loads((path / "summary.json").read_text(encoding="utf8"))
    cases = list(_inputs(summary, exponent))
    if jobs == 1:
        rows = list(map(_evaluate, cases))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            rows = list(pool.map(_evaluate, cases))
    ref, joint = rows[0], rows[4]
    phases = [r for r in rows if r["label"] == "phase"]
    samples = [r for r in rows if r["label"] == "sensitivity"]
    phase_average = logsum10([r["log10_events"] for r in phases]) - math.log10(len(phases))
    summary = {
        "changes_joint_minus_reference": {
            k: joint[k] - ref[k]
            for k in (
                "log10_events",
                "log10_gain",
                "interference_factor",
                "log10_subspace_gain_bound",
            )
        },
        "phase_average_log10_events": phase_average,
        "peak_events_over_phase_average": 10
        ** (max(r["log10_events"] for r in phases) - phase_average),
        "gain_refinement": {r["label"]: r["log10_gain"] for r in rows[:5]},
        "sensitivity_design": {"seed": 1441, "samples_per_host": 2**exponent, "ranges": RANGES},
        "sensitivity_cases": len(samples),
        "sensitivity_best": max(samples, key=lambda r: r["log10_gain"]),
        "sensitivity_max_edge_fraction": max(r["max_edge_contact_fraction"] for r in samples),
        "sensitivity_cases_at_or_above_parity": sum(r["log10_gain"] >= 0 for r in samples),
        "scope": "Numerical checks and illustrative ranges only. No probability distribution or physical error bar.",
    }
    save_csv(path / "audit.csv", rows)
    save_json(path / "audit.json", summary)
    return summary
