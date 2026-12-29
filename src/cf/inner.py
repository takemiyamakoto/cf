"""Replay the D–D dynamics with a tabulated finite potential through coalescence.

The inner archive supplies total free energies with the singular intra-pair
repulsion removed. It has its own energy zero. Only *differences* between
points in the same periodic cell are added to the archived outer potential.
"""

from __future__ import annotations

import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline, PchipInterpolator
from threadpoolctl import threadpool_limits

from . import approach, barrier, nonlinear, qe, study
from .inner_dft import RADII
from .nonlinear import C, Mesh, _key, _label
from .screening import _results

VARIANTS = ("direct", "join040", "cubic", "quadratic")
FINE = Mesh(64, 0.0015, 160)


def _grid(record):
    source = record["inner"]
    if any(source[k] != record[k] for k in ("material", "pair", "strain")) or not math.isclose(
        source["reference_a"], record["reference_a"], abs_tol=1e-7, rel_tol=0
    ):
        raise ValueError("inner and outer paths describe different cells or pairs")
    points = source["points"]
    if any(p.get("converged", True) is not True for p in points):
        raise ValueError("unconverged inner calculation")
    r = np.array([p["r_a"] for p in points], dtype=float)
    f = np.array([p["finite_ha"] for p in points], dtype=float)
    if not np.array_equal(r, RADII) or f.shape != r.shape or not np.isfinite(f).all():
        raise ValueError("missing or invalid periodic energy knots")
    if abs(f[0] - f[1]) * qe.HA_EV > 1e-3:
        raise ValueError("the electronic limit disagrees with the innermost point")
    return r, f


def _check_energies(data, task, *, kpoint="Gamma"):
    """Validate energy accounting in the archive without importing the PBE solver."""
    if (
        data["kpoint"] != kpoint
        or data["xc"] != "PBE"
        or data["temperature_ev"] != 0.2
        or data["multiplicity"] != task[6]
    ):
        raise ValueError("inner solver settings do not match the periodic study")
    ne = sum(qe.ELECTRONS[s] for s in task[3].atoms.get_chemical_symbols())
    for p in data["points"]:
        electronic = (
            p["one_body_ha"]
            + p["hartree_ha"]
            + p["xc_ha"]
            - p["entropy_kb"] * data["temperature_ev"] / qe.HA_EV
        )
        if not (
            abs(p["electronic_free_ha"] - electronic) < 1e-9
            and abs(p["finite_ha"] - (electronic + p["regular_ion_ha"])) < 1e-9
            and 0 <= p["residual_ha"] < 3e-7
            and abs(p["electrons"] - ne) < 1e-8
            and math.isfinite(p["quadrature_e"])
        ):
            raise ValueError("inconsistent periodic energy, electron count or SCF residual")


def load_path(source, outer, task, *, verify=False):
    """Read a Γ-point inner path and its corresponding shifted-mesh outer path."""
    record, _ = nonlinear.load_path(outer, task, verify=verify)
    path = Path(source) / "periodic" / (task[2] + ".json")
    record["inner"] = json.loads(path.read_text(encoding="utf-8"))
    _grid(record)
    _check_energies(record["inner"], task)
    return record


class Surface:
    """Value-matched inner curve with the previous confining wall at large r."""

    def __init__(self, record, variant="direct"):
        if variant not in VARIANTS:
            raise ValueError("unknown inner potential")
        self.variant = variant
        self.exterior = nonlinear.Surface(record)
        self.reference = self.exterior.reference
        self.outer = self.exterior.outer
        self.join = 0.40 if variant == "join040" else 0.20
        if self.exterior.inner != 0.2 or self.join not in self.exterior.curve.x:
            raise ValueError("missing outer matching energy")
        self.radii, self.finite_ha = _grid(record)
        j = np.searchsorted(self.radii, self.join)
        r = self.radii[: j + 1]
        self.aligned = float(self.exterior.curve(self.join)) + qe.HA_EV * (
            self.finite_ha - self.finite_ha[j]
        )
        slope = float(self.exterior.curve(self.join, 1))
        if variant == "quadratic":
            # Rebuild the original control from exactly its two boundary values.
            y0 = self.exterior.w0 - self.join * slope / 2
            self.curve = CubicHermiteSpline(
                [0.0, self.join], [y0, self.exterior.w0], [0.0, slope], extrapolate=False
            )
        else:
            # At 0.20 Å the next sample at 0.25 Å informs the inner-side derivative.
            dy = PchipInterpolator(self.radii, self.aligned, extrapolate=False)(r, 1)
            dy[0] = 0.0
            if variant == "cubic":
                # Avoid transmitting SCF precision noise across eight decades
                # of distance. Keep the local slopes through the 0.001 Å knot.
                k = np.searchsorted(r, 0.001)
                fit = CubicSpline(
                    r[k:],
                    self.aligned[k : j + 1],
                    bc_type=((1, dy[k]), (1, slope)),
                    extrapolate=False,
                )
                dy[k:] = fit(r[k:], 1)
            self.curve = CubicHermiteSpline(r, self.aligned[: j + 1], dy, extrapolate=False)
        self.slope_jump = slope - float(self.curve(self.join, 1))

    def finite(self, r_a):
        """Finite part relative to the original sites, including at r = 0."""
        r = np.asarray(r_a, float)
        if not np.isfinite(r).all() or np.any(r < 0):
            raise ValueError("nonnegative finite radii required")
        x = np.maximum(r, self.join)
        return np.where(
            r < self.join, self.curve(np.minimum(r, self.join)), self.exterior(x) - C / x
        )

    def __call__(self, r_a):
        r = np.asarray(r_a, float)
        if not np.isfinite(r).all() or np.any(r <= 0):
            raise ValueError("the total energy requires a positive separation")
        if self.variant == "quadratic":
            return self.exterior(r)
        # Never evaluate the old extrapolation when solving the new surfaces.
        v = self.exterior(np.maximum(r, self.join))
        return np.where(r < self.join, C / r + self.curve(np.minimum(r, self.join)), v)


def _identity(record):
    return dict(zip(("material", "strain", "bond", "mesh"), _label(record), strict=True))


def points(record):
    """Expose residuals and total potentials. The point-charge pole has no value at 0."""
    direct, old, wide = (Surface(record, v) for v in ("direct", "quadratic", "join040"))
    r = direct.radii
    a, b, c = (s.finite(r) for s in (direct, old, wide))
    for i, x in enumerate(r):
        yield dict(
            **_identity(record),
            r_a=x,
            finite_ha=direct.finite_ha[i],
            aligned_finite_ev=direct.aligned[i],
            direct_finite_ev=a[i],
            quadratic_finite_ev=b[i],
            join040_finite_ev=c[i],
            direct_ev=C / x + a[i] if x else None,
            quadratic_ev=C / x + b[i] if x else None,
            join040_ev=C / x + c[i] if x else None,
            difference_ev=a[i] - b[i],
        )


def _action(record, surface, ground):
    knots = [*surface.radii, *(p["r_a"] for p in record["points"])]
    turn, stops, decades = barrier.action(surface, ground, knots)
    total = float(decades.sum())
    below = float(decades[stops <= 0.2].sum())
    if not (0 < below < total and math.isfinite(total)):
        raise ArithmeticError("unresolved inner tunneling integral")
    return dict(
        **_identity(record),
        variant=surface.variant,
        join_a=surface.join,
        ground_ev=ground,
        finite_000_ev=float(surface.finite(0.0)),
        delta_010_ev=float(surface(0.10)),
        delta_020_ev=float(surface(0.20)),
        inner_turn_a=turn,
        ground_action_decades=total,
        below_020_decades=below,
        below_020_fraction=below / total,
        join_slope_jump_ev_a=surface.slope_jump,
    )


def run_path(record):
    """Run all four models on one matched path. Return thermal, driven and action rows."""
    thermal, driven, checks = [], [], []
    with threadpool_limits(limits=1):
        for variant in VARIANTS:
            path = Surface(record, variant)
            t, d = nonlinear.run(record, variant=variant, potential=path)
            thermal.extend(t)
            driven.extend(d)
            checks.append(_action(record, path, t[0]["ground_ev"]))
    for rows, key, value, change in (
        (driven, "phase_deg", "log10_gain", "log10_gain_change"),
        (thermal, "temperature_k", "log10_rate_s", "log10_rate_change"),
    ):
        old = {r[key]: r[value] for r in rows if r["variant"] == "quadratic"}
        for row in rows:
            row[change] = row[value] - old[row[key]]
    return thermal, driven, checks


def _preferred(rows):
    mesh = {}
    for row in rows:
        k = _key(row)[:3]
        mesh[k] = max(row["mesh"], mesh.get(k, 0))
    return [r for r in rows if r["mesh"] == mesh[_key(r)[:3]]]


def _map(job, items, jobs):
    if jobs < 1:
        raise ValueError("jobs must be positive")
    if jobs == 1:
        return list(map(job, items))
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        return list(pool.map(job, items))


def _refined_run(rec):
    with threadpool_limits(limits=1):
        _, rows = nonlinear.run(rec, mesh=FINE, potential=Surface(rec))
    # The 64-state control does not include a corresponding quadratic replay.
    for row in rows:
        row["log10_gain_change"] = None
    return rows


def refine(records, driven, jobs=1):
    """Recompute direct cases on finer nuclear meshes, holding the electrons fixed."""
    direct = [r for r in driven if r["variant"] == "direct"]
    selected = {
        _key(max(group, key=lambda d: d[key]))
        for group, key in (
            (direct, "log10_gain"),
            (_preferred(direct), "log10_gain"),
            (direct, "max_edge_contact_fraction"),
        )
    }
    selected.update(_key(d) for d in direct if d["mesh"] == 4 or d["steps"] > Mesh.steps)
    cases = [rec for rec in records if _label(rec) in selected]
    rows = []
    for rec, new in zip(cases, _map(_refined_run, cases, jobs), strict=True):
        rows.extend(r for r in direct if _key(r) == _label(rec))
        rows.extend(new)
    return rows


def _check_rows(records, rows, column=None, values=(None,)):
    labels = {_label(r) for r in records}
    keys = {(_key(r), r["variant"], r.get(column)) for r in rows}
    expected = {(label, v, x) for label in labels for v in VARIANTS for x in values}
    if not labels or len(labels) != len(records) or len(rows) != len(keys) or keys != expected:
        raise ValueError("incomplete or duplicated path/model results")


def _summary(rows):
    delta = [d["log10_gain_change"] for d in rows]
    return dict(
        **_results(rows), min_log10_gain_change=min(delta), max_log10_gain_change=max(delta)
    )


def aggregate(records, thermal, driven, barrier, out, refined=()):
    """Write a complete replay or the results of a subset of selected paths."""
    plan = study.Plan()
    _check_rows(records, thermal, "temperature_k", plan.temperatures_k)
    _check_rows(records, driven, "phase_deg", plan.phases_deg)
    _check_rows(records, barrier)
    preferred = _preferred(driven)
    direct = [d for d in preferred if d["variant"] == "direct"]
    leaders = [
        max((d for d in direct if d["material"] == name), key=lambda d: d["log10_gain"])
        for name in sorted({d["material"] for d in direct})
    ]
    leaders.sort(key=lambda d: -d["log10_gain"])
    distinct = {}
    for rec in records:
        key = _label(rec)[:3]
        if key in distinct and distinct[key] != rec["inner"]:
            raise ValueError("different inner data for the same geometry")
        distinct[key] = rec["inner"]
    table = {v: _summary([r for r in preferred if r["variant"] == v]) for v in VARIANTS}
    profile = [p for rec in records for p in points(rec)]
    energies = [p for data in distinct.values() for p in data["points"]]
    result = dict(
        electronic_points=len(energies),
        max_inner_residual_ha=max(p["residual_ha"] for p in energies),
        max_quadrature_error_e=max(abs(p["quadrature_e"] - p["electrons"]) for p in energies),
        max_occupation_error_e=max(abs(p["electrons"] - round(p["electrons"])) for p in energies),
        inner_paths=len(distinct),
        paths=len(records),
        thermal_rows=len(thermal),
        mesh_settings=asdict(Mesh()),
        max_step_fs=nonlinear.MAX_STEP_FS,
        variants=table,
        all_rows=_summary(driven),
        all_new=_summary([r for r in driven if r["variant"] != "quadratic"]),
        all_direct=_summary([r for r in driven if r["variant"] == "direct"]),
        max_thermal_edge=max(t["edge_contact_fraction"] for t in thermal),
        max_outer_probability=max(t["beyond_outer_prob"] for t in thermal),
        versions={pkg: version(pkg) for pkg in ("ase", "numpy", "scipy", "spglib")},
    )
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    if refined:
        base = {(_key(d), d["phase_deg"]): d for d in driven if d["variant"] == "direct"}
        coarse = {(_key(d), d["phase_deg"]): d for d in refined if d["levels"] == Mesh.levels}
        fine = {(_key(d), d["phase_deg"]): d for d in refined if d["levels"] == FINE.levels}
        if (
            coarse.keys() != fine.keys()
            or len(refined) != 2 * len(coarse)
            or any(base.get(k) != v for k, v in coarse.items())
            or any(v["variant"] != "direct" for v in fine.values())
        ):
            raise ValueError("inconsistent refinement comparisons")
        result["refinement"] = dict(
            pairs=len(fine),
            max_abs_log10_gain_difference=max(
                abs(fine[k]["log10_gain"] - coarse[k]["log10_gain"]) for k in fine
            ),
        )
        study.save_csv(out / "refinement.csv", refined)
    for name, rows in (
        ("thermal", thermal),
        ("driven", driven),
        ("barrier", barrier),
        ("leaders", leaders),
        ("points", profile),
    ):
        study.save_csv(out / f"{name}.csv", rows)
    study.save_json(out / "summary.json", result)
    return result


def rerun(source, outer, out, jobs=1, *, refine=False, verify=False):
    """Load the paired archives, then solve every outer grid independently."""
    records = [load_path(source, outer, task, verify=verify) for task in approach.datasets()]
    return run_records(records, out, jobs, include_refinement=refine)


def run_records(records, out, jobs=1, *, include_refinement=False):
    """Process an explicit subset of the electronic archive."""
    records = list(records)
    results = _map(run_path, records, jobs)
    thermal, driven, checks = ([row for group in results for row in group[i]] for i in range(3))
    refined = refine(records, driven, jobs) if include_refinement else []
    return aggregate(records, thermal, driven, checks, out, refined)


def add_arguments(parser):
    parser.add_argument("--source", type=Path, default=Path("results/inner"))
    parser.add_argument("--outer", type=Path, default=Path("results/nonlinear"))
    parser.add_argument("--out", type=Path, default=Path("run/inner"))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--verify", action="store_true", help="reconstruct outer energies from XML")
    parser.add_argument(
        "--checks", action="store_true", help="compare the archived electronic controls"
    )
    parser.add_argument("--plot", action="store_true", help="render the potential and gain figures")


def execute(args):
    if args.out.resolve() == args.outer.resolve():
        raise ValueError("the output directory would overwrite the outer reference study")
    summary = rerun(
        args.source, args.outer, args.out, args.jobs, refine=args.refine, verify=args.verify
    )
    if args.checks:
        from .inner_checks import compare

        study.save_csv(args.out / "checks.csv", list(compare(args.source, args.outer)))
    if args.plot:
        from .inner_figure import render

        render(args.out, args.out)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        print(json.dumps(execute(args), indent=2, allow_nan=False))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
