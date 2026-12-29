"""Conditional finite-time product bound for an arbitrary interior Hamiltonian."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from . import approach, dynamics, inner, nonlinear, pair, study

# Fixed physical radii on both numerical meshes. R encloses the largest
# microscopic channel radius. X lies inside the repulsive Coulomb barrier.
RADIUS_FM = 50.0
SAMPLE_FM = 300.0
MAX_RELEASE_EV = 4.1e6
FM_A = 1.0e-5


def norm_factors(radius_a, sample_a):
    """Bounds on ||1-χ|| and ||[H,χ]|| for states with unit tail norm at X.

    Multiply both factors by (sum_n |u_n(X)|²)^1/2 in Å^(-1/2).
    """
    r, x = radius_a, sample_a
    if not (0 < 2 * r < x < math.inf):
        raise ValueError("require 0 < 2R < X")
    value = 2 * r / x
    derivative = 1 / (x - 2 * r)
    endpoint = math.sqrt(2 * r) * value
    commutator = pair._KINETIC * math.sqrt(r) * (6 * value / r**2 + 3 * derivative / r)
    return endpoint, commutator


def estimate(log10_tail_norm, segments, duration_fs, positive_work_ev):
    """Evaluate the continuum inequality using a supplied log10 amplitude norm."""
    if (
        type(segments) is not int
        or segments < 1
        or not math.isfinite(log10_tail_norm)
        or not 0 < duration_fs < math.inf
        or not 0 < positive_work_ev < math.inf
    ):
        raise ValueError("invalid time, amplitude, segment count or reference work")
    endpoint, commutator = norm_factors(RADIUS_FM * FM_A, SAMPLE_FM * FM_A)
    ends = 2 * segments * endpoint
    propagation = commutator * duration_fs / dynamics.HBAR
    log_error = log10_tail_norm + math.log10(ends + propagation)
    probability = min(0.0, 2 * log_error)
    return dict(
        segments=segments,
        radius_fm=RADIUS_FM,
        sample_fm=SAMPLE_FM,
        max_release_ev=MAX_RELEASE_EV,
        log10_tail_norm=log10_tail_norm,
        log10_endpoints=log10_tail_norm + math.log10(ends),
        log10_propagation=log10_tail_norm + math.log10(propagation),
        log10_probability_bound=probability,
        log10_window_bound=probability + math.log10(MAX_RELEASE_EV) - math.log10(positive_work_ev),
    )


def _tail(spectrum, surface):
    """Check convexity up to X and extract the normalized reference amplitudes."""
    x = SAMPLE_FM * FM_A
    index = round(x / spectrum.dx_a) - 1
    if index < 0 or not math.isclose(spectrum.x_a[index], x, rel_tol=1e-13):
        raise ValueError("sampling radius is not on the selected mesh")
    # V(r) = C/r + W(r). Bound C/r from below and find minima of the cubic W
    # by checking all knots and stationary points on the whole interval.
    if x > surface.join:
        raise ValueError("sample point beyond the inner curve")
    knots = surface.curve.x
    critical = surface.curve.derivative().roots(extrapolate=False)
    points = np.r_[0.0, x, knots[knots <= x], critical[(critical > 0) & (critical < x)]]
    floor = inner.C / x + float(np.min(surface.curve(points)))
    margin = floor - float(np.max(spectrum.energies_ev))
    if not 0 < margin < math.inf:
        raise ValueError("convex inner tail is not guaranteed")
    tail = spectrum.psi[:, index]
    if not np.isfinite(tail).all() or np.any(tail <= 0):
        raise ArithmeticError("unresolved reference amplitudes")
    # hypot keeps the norm stable even for exceptionally small tails.
    return math.log10(math.hypot(*tail)), margin


def _calculate(task):
    record, variant, mesh, group = task
    with threadpool_limits(limits=1):
        surface = inner.Surface(record, variant)
        spectrum = nonlinear.spectrum(surface, mesh)[0]
        log_norm, margin = _tail(spectrum, surface)
    gap = spectrum.energies_ev[1] - spectrum.energies_ev[0]
    steps = mesh.steps_for_gap(gap)
    drive = dynamics.Drive(steps_per_cycle=steps)
    cycles = 2 * drive.cycles + drive.gap + drive.ringdown
    duration = cycles * 2 * math.pi * dynamics.HBAR / gap
    for row in group:
        if steps != row["steps"] or not math.isclose(duration, row["duration_fs"], rel_tol=1e-6):
            raise ValueError("drive schedule disagrees with the reference spectrum")
        row.update(
            barrier_margin_ev=margin,
            **estimate(log_norm, 2 * cycles * steps, row["duration_fs"], row["positive_work_ev"]),
        )
    return group


def _tasks(source, records):
    """Read the reference schedule and work, without using any reaction probabilities."""
    source = Path(source)
    plan = study.Plan()
    for name, mesh in (("driven", nonlinear.Mesh()), ("refinement", inner.FINE)):
        filename = source / (name + ".csv")
        if name == "refinement" and not filename.exists():
            continue
        groups = {}
        with filename.open(encoding="utf-8", newline="") as stream:
            for index, raw in enumerate(csv.DictReader(stream), 1):
                row = dict(
                    dataset=name,
                    row_id=index,
                    material=raw["material"],
                    strain=float(raw["strain"]),
                    bond=raw["bond"],
                    mesh=int(raw["mesh"]),
                    variant=raw["variant"],
                    levels=int(raw["levels"]),
                    dx_a=float(raw["dx_a"]),
                    steps=int(raw["steps"]),
                    temperature_k=float(raw["temperature_k"]),
                    phase_deg=float(raw["phase_deg"]),
                    duration_fs=float(raw["duration_fs"]),
                    positive_work_ev=float(raw["positive_work_ev"]),
                )
                key = nonlinear._key(row)
                if (
                    key not in records
                    or (row["levels"], row["dx_a"]) != (mesh.levels, mesh.dx_a)
                    or row["variant"] not in inner.VARIANTS
                    or (name == "refinement" and row["variant"] != "direct")
                ):
                    raise ValueError("unmatched source row")
                groups.setdefault((key, row["variant"]), []).append(row)
        if name == "driven" and len(groups) != len(records) * len(inner.VARIANTS):
            raise ValueError("incomplete driven archive")
        for (key, variant), group in groups.items():
            if sorted(r["phase_deg"] for r in group) != sorted(plan.phases_deg):
                raise ValueError("missing or duplicate pulse phases")
            yield records[key], variant, mesh, group


def rerun(source, out, *, inner_root="results/inner", outer_root="results/nonlinear", jobs=1):
    records = {}
    for task in approach.datasets():
        record = inner.load_path(inner_root, outer_root, task)
        records[nonlinear._label(record)] = record
    groups = inner._map(_calculate, list(_tasks(source, records)), jobs)
    rows = sorted((r for group in groups for r in group), key=lambda r: (r["dataset"], r["row_id"]))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    study.save_csv(out / "window_bound.csv", rows)
    return dict(count=len(rows), best=max(rows, key=lambda r: r["log10_window_bound"]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("results/nuclear"))
    parser.add_argument("--inner-root", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer-root", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    print(json.dumps(rerun(**vars(parser.parse_args(argv))), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
